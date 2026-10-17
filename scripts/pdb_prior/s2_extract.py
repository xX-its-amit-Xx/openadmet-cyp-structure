"""Step 2a: per-entry extraction of residue-frame contact records from the downloaded mmCIFs.
    python s2_extract.py <work_dir> <shard> <nshards> [cif_dir]
For each BioLiP ligand instance (dedup by pdb/ligand chain/resnum/code; contacts are taken against ALL protein
chains of model 0) and each heavy ligand atom `a` with a CCD class, every standard non-Gly residue r with a
SIDE-CHAIN heavy atom within 4.5 A of `a` yields one record (rtype, rotamer bin 0..8, class, a in r's N-CA-C frame).
Records outside the +-8 A box are not stored (they have no precedent by construction).
Output: <work>/records/shard_XXXX.npz  (site table + pair records + residue-level records). Resumable."""
import sys, gzip, warnings
from pathlib import Path
import numpy as np
import pandas as pd
import gemmi
from scipy.spatial import cKDTree
sys.path.insert(0, str(Path(__file__).parent))
from common import *

warnings.filterwarnings("ignore")
W = Path(sys.argv[1]); shard = int(sys.argv[2]); nsh = int(sys.argv[3])
CIF = Path(sys.argv[4]) if len(sys.argv) > 4 else W / "cif"
out = W / "records"; out.mkdir(exist_ok=True)
of = out / f"shard_{shard:04d}.npz"
if of.exists():
    print("done already"); sys.exit(0)

sites = pd.read_parquet(W / "sites.parquet", columns=["pdb", "chain", "code", "lchain", "lserial", "lresnum"])
sites["pdb"] = sites.pdb.str.lower()
ent = sorted(sites.pdb.unique())
mine = set(ent[shard::nsh])
sites = sites[sites.pdb.isin(mine)].drop_duplicates(["pdb", "lchain", "lresnum", "code"])
cc = pd.read_parquet(W / "ccd_atomclass.parquet")
cc = cc[cc.code.isin(set(sites.code))]
CCD = {c: dict(zip(g.atom, g.cls)) for c, g in cc.groupby("code")}

site_rows, P_site, P_r, P_b, P_k, P_xyz, R_site, R_r, R_b = [], [], [], [], [], [], [], [], []
stats = dict(entries=0, missing_file=0, parse_fail=0, lig_not_found=0, atoms_no_class=0, sites=0, res_skipped_incomplete=0)
for pdb, sg in sites.groupby("pdb"):
    f = CIF / f"{pdb}.cif.gz"
    if not f.exists():
        stats["missing_file"] += 1; continue
    try:
        st = gemmi.read_structure(str(f))
        st.remove_alternative_conformations(); st.remove_hydrogens()
        md = st[0]
        date = st.info["_pdbx_database_status.recvd_initial_deposition_date"] if "_pdbx_database_status.recvd_initial_deposition_date" in st.info else ""
        year = int(date[:4]) if date[:4].isdigit() else 0
        res_ = float(st.resolution) if st.resolution else 0.0
    except Exception:
        stats["parse_fail"] += 1; continue
    stats["entries"] += 1
    # protein side-chain atoms and per-residue frames
    sc_xyz, sc_res = [], []
    resinfo = []   # (rtype, rbin, origin, rot)
    for ch in md:
        for r in ch:
            if r.name not in AAI or r.name == "GLY":
                continue
            at = {a.name: np.array([a.pos.x, a.pos.y, a.pos.z]) for a in r}
            if not all(k in at for k in ("N", "CA", "C")):
                stats["res_skipped_incomplete"] += 1; continue
            rb = rot_bin(r.name, at)
            if rb < 0:
                stats["res_skipped_incomplete"] += 1; continue
            try:
                o, R = frame(at)
            except Exception:
                continue
            idx = len(resinfo)
            resinfo.append((AAI[r.name], rb, o, R))
            for n, p in at.items():
                if n not in BACKBONE:
                    sc_xyz.append(p); sc_res.append(idx)
    if not resinfo or not sc_xyz:
        continue
    sc_xyz = np.array(sc_xyz); sc_res = np.array(sc_res)
    tree = cKDTree(sc_xyz)
    for _, s in sg.iterrows():
        lig = None
        for ch in md:
            if ch.name != s.lchain:
                continue
            for r in ch:
                if r.name == s.code and str(r.seqid.num) == str(s.lresnum).strip():
                    lig = r; break
            if lig is not None: break
        if lig is None:
            stats["lig_not_found"] += 1; continue
        cm = CCD.get(s.code, {})
        la, lc = [], []
        for a in lig:
            if a.element.name in ("H", "D"): continue
            if a.name in cm:
                la.append([a.pos.x, a.pos.y, a.pos.z]); lc.append(cm[a.name])
            else:
                stats["atoms_no_class"] += 1
        if len(la) < HEAVY_MIN - 2:
            continue
        la = np.array(la); lc = np.array(lc)
        sid = len(site_rows)
        site_rows.append((pdb, s.code, s.chain, s.lchain, str(s.lresnum).strip(), year, res_, len(la)))
        stats["sites"] += 1
        hits = tree.query_ball_point(la, CONTACT)
        seen_res = set()
        for ai, hl in enumerate(hits):
            if not hl: continue
            for ridx in set(sc_res[hl].tolist()):
                rt, rb, o, R = resinfo[ridx]
                loc = R @ (la[ai] - o)
                seen_res.add(ridx)
                if np.all(np.abs(loc) < HALF):
                    P_site.append(sid); P_r.append(rt); P_b.append(rb); P_k.append(lc[ai]); P_xyz.append(loc)
        for ridx in seen_res:
            R_site.append(sid); R_r.append(resinfo[ridx][0]); R_b.append(resinfo[ridx][1])

np.savez_compressed(of,
    site=np.array(P_site, np.int32), r=np.array(P_r, np.uint8), b=np.array(P_b, np.uint8), k=np.array(P_k, np.uint8),
    xyz=np.array(P_xyz, np.float16).reshape(-1, 3),
    rs_site=np.array(R_site, np.int32), rs_r=np.array(R_r, np.uint8), rs_b=np.array(R_b, np.uint8),
    site_pdb=np.array([x[0] for x in site_rows]), site_code=np.array([x[1] for x in site_rows]),
    site_chain=np.array([x[2] for x in site_rows]), site_lchain=np.array([x[3] for x in site_rows]),
    site_lres=np.array([x[4] for x in site_rows]), site_year=np.array([x[5] for x in site_rows], np.int16),
    site_resn=np.array([x[6] for x in site_rows], np.float32), site_nat=np.array([x[7] for x in site_rows], np.int16))
print(shard, stats, len(P_site), flush=True)
