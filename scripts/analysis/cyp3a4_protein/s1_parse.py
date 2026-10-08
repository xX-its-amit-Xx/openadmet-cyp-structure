"""Stage 1: parse all CYP3A4 (UniProt P08684) mmCIFs -> per-chain heme frame, protein atoms, ligands.

Everything is expressed in the heme frame of xengine.heme_frame (Fe origin, z = distal normal, x from
propionate O). Residue numbering is canonicalised from the axial Cys: canon = auth_seq - (auth_Cys - 442).
Output: a pickle in the scratchpad (not in the repo) + a small manifest CSV in data/processed/...
"""
import sys, os, glob, json, pickle
from pathlib import Path
import numpy as np, gemmi
os.environ["PYTHONDONTWRITEBYTECODE"] = "1"; sys.dont_write_bytecode = True
ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))
from cypstruct.xengine import heme_frame
from cypstruct.targets import HEME_ALIASES, IGNORE_HET

OUT = Path(sys.argv[1])
ref = ROOT / "data/reference/rcsb"
WATERS = {"HOH", "DOD"}
rows = []
for f in sorted(ref.glob("*.cif")):
    pid = f.stem[:4].upper()
    try:
        blk = gemmi.cif.read(str(f)).sole_block()
        acc = [a.strip("'\"") for a in blk.find_values("_struct_ref.pdbx_db_accession")]
        if "P08684" not in acc:
            continue
        st = gemmi.read_structure(str(f)); st.remove_hydrogens()
        st.setup_entities()
    except Exception as e:
        print("FAIL", pid, e); continue
    res_meta = {"pdb": pid, "resolution": float(st.resolution) if st.resolution else np.nan}
    m = st[0]
    # protein atoms (first altloc only handled by gemmi via altloc filter below)
    def atoms_of(res):
        out = []
        seen = set()
        for a in res:
            if a.altloc not in ("\0", "A", "1") : continue
            if a.name in seen: continue
            seen.add(a.name); out.append(a)
        return out
    hemes = []
    for ch in m:
        for r in ch:
            if r.name in HEME_ALIASES and r.het_flag == "H":
                fe = [a for a in r if a.element.name.upper() == "FE"]
                if fe: hemes.append((ch.name, r, fe[0]))
    ns = gemmi.NeighborSearch(m, st.cell, 6).populate()
    for hchain, hres, fe in hemes:
        # axial cys: CYS SG within 3.2 A of Fe
        sg = None
        for mk in ns.find_atoms(fe.pos, "\0", radius=3.3):
            cra = mk.to_cra(m)
            if cra.residue.name == "CYS" and cra.atom.name == "SG":
                sg = cra; break
        if sg is None: continue
        pchain = sg.chain.name
        cys_num = sg.residue.seqid.num
        off = cys_num - 442
        prot = []  # (canon, resname, atomname, element, xyz)
        for ch in m:
            if ch.name != pchain: continue
            for r in ch:
                if r.het_flag == "H" and r.name not in ("MSE",): continue
                for a in atoms_of(r):
                    prot.append((r.seqid.num - off, r.name, a.name, a.element.name, (a.pos.x, a.pos.y, a.pos.z)))
        hxyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in atoms_of(hres)])
        helem = [a.element.name for a in atoms_of(hres)]
        hname = [a.name for a in atoms_of(hres)]
        fr = heme_frame(hxyz, helem, np.array([sg.atom.pos.x, sg.atom.pos.y, sg.atom.pos.z]))
        if fr is None: print("noframe", pid, hchain); continue
        feP, n, x = fr; y = np.cross(n, x)
        R = np.stack([x, y, n], 1)
        def tf(p): return (np.asarray(p, float) - feP) @ R
        P = np.array([p[4] for p in prot]); Pf = tf(P)
        prot_t = [(p[0], p[1], p[2], p[3]) for p in prot]
        # ligands: non-polymer, non-heme, non-ignored, not water; assigned to this chain if it contacts it most
        ligs = []
        for ch in m:
            for r in ch:
                if r.het_flag != "H" or r.name in HEME_ALIASES or r.name in WATERS or r.name in IGNORE_HET: continue
                at = atoms_of(r)
                at = [a for a in at if a.element.name != "H"]
                if len(at) < 6: continue
                xyz = np.array([[a.pos.x, a.pos.y, a.pos.z] for a in at])
                # contacts with this protein chain
                d = np.linalg.norm(xyz[:, None, :] - P[None, :, :], axis=2)
                ncont = int((d.min(axis=1) < 4.5).sum())
                dh = np.linalg.norm(xyz - np.array(feP), axis=1).min()
                ligs.append(dict(code=r.name, lchain=ch.name, seq=r.seqid.num, elems=[a.element.name for a in at],
                                 names=[a.name for a in at], xyz_f=tf(xyz), ncont=ncont, minFe=float(dh),
                                 occ=float(np.mean([a.occ for a in at])), bmean=float(np.mean([a.b_iso for a in at]))))
        rows.append(dict(pdb=pid, chain=pchain, hchain=hchain, off=off, res=res_meta["resolution"],
                         fe_sg=float(np.linalg.norm(np.array([sg.atom.pos.x, sg.atom.pos.y, sg.atom.pos.z]) - np.array(feP))),
                         prot_meta=prot_t, prot_f=Pf, ligs=ligs, heme_f=tf(hxyz), heme_names=hname, heme_elem=helem,
                         sg_f=tf([sg.atom.pos.x, sg.atom.pos.y, sg.atom.pos.z])))
pickle.dump(rows, open(OUT, "wb"))
print(len(rows), "chains;", len({r["pdb"] for r in rows}), "entries")
