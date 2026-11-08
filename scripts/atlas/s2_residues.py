"""W9 step 2: residue table (geometry descriptors R1-R5, R8, error + hardness) for CYP3A4 (20) and PXR (184).
Writes data/processed/atlas/residues_geom.csv and ligand_geom.csv. Resumable per structure (cache in D:/cyp_scratch/atlas/res_cache).
python -P scripts/atlas/s2_residues.py"""
import sys, pickle
sys.path.insert(0, str(Path := __import__("pathlib").Path(__file__).parent))
from common import *

CACHE = SC / "res_cache"; CACHE.mkdir(exist_ok=True)
al = aligner()

def region_types(res):
    keys = sorted(res); ca = {k: res[k][1]["CA"][0] for k in keys if "CA" in res[k][1]}
    def d(i, j):
        return np.linalg.norm(ca[i] - ca[j]) if (i in ca and j in ca) else np.nan
    out = {}
    for k in keys:
        h = [d(k + o, k + o + 3) for o in (-1, 0, 1)]; s = [d(k + o, k + o + 2) for o in (-1, 0, 1)]
        h, s = np.nanmean(h) if not np.all(np.isnan(h)) else np.nan, np.nanmean(s) if not np.all(np.isnan(s)) else np.nan
        out[k] = "helix" if (h == h and 4.6 <= h <= 5.6) else ("strand" if (s == s and s >= 6.0) else "loop")
    return out

def one(chal, sid, truth_path, tchain, lig_sel, pred_loader, lig_name="LIG"):
    cf = CACHE / f"{chal}_{sid}.pkl"
    if cf.exists(): return pickle.load(open(cf, "rb"))
    st = prep(gemmi.read_structure(str(truth_path)))
    raw = gemmi.read_structure(str(truth_path))
    ch = st[0][tchain]; tr = chain_res(ch)
    lres = [r for r in ch if r.name == lig_name]
    if lig_sel is not None: lres = [r for r in lres if r.seqid.num == lig_sel]
    lres = max(lres, key=len); lxyz, lel, lb = lig_atoms(lres)
    # occupancy flag from the file with altlocs kept
    occ_lt1 = {}
    for r in raw[0][tchain]:
        if is_aa(r): occ_lt1[r.seqid.num] = occ_lt1.get(r.seqid.num, 0) or int(any(a.occ < 0.999 or a.altloc != "\0" for a in r))
    mr = pred_loader(tr)
    shared = sorted(set(tr) & set(mr) & {k for k in tr if "CA" in tr[k][1]} & {k for k in mr if "CA" in mr[k][1]})
    Pm = np.array([mr[r][1]["CA"][0] for r in shared]); Q = np.array([tr[r][1]["CA"][0] for r in shared])
    R, t, dd, keep = robust_fit(Pm, Q)
    reg = region_types(tr)
    bm = {k: float(np.mean([v[1] for v in tr[k][1].values()])) for k in tr}
    bz = {k: (bm[k] - np.mean(list(bm.values()))) / (np.std(list(bm.values())) + 1e-9) for k in bm}
    rows = []
    for i, r in enumerate(shared):
        rn, ta = tr[r]; ma = {n: (v[0] @ R.T + t, v[1], v[2]) for n, v in mr[r][1].items()}
        allxyz = np.array([v[0] for v in ta.values()])
        dl = float(np.linalg.norm(allxyz[:, None] - lxyz[None], axis=2).min())
        rows.append(dict(challenge=chal, id=sid, resnum=r, resname=rn, ca_disp=float(dd[i]), sc_rmsd=float(sc_rmsd(rn, ta, ma)), d_lig=dl,
                         region=reg[r], gating=int(reg[r] == "loop" and dl <= 6.0), Bz=float(bz[r]), occ_lt1=int(occ_lt1.get(r, 0))))
    # ligand-level truth geometry
    prot_xyz = np.array([v[0] for k in tr for v in tr[k][1].values()]); prot_el = [None]
    D = np.linalg.norm(lxyz[:, None] - prot_xyz[None], axis=2)
    pel = np.array([a.element.name for k in tr for a in [None] for _ in []]) if False else None
    # polar contacts: ligand N/O vs protein N/O within 3.5 A
    pn = [(v[0], n) for k in tr for n, v in tr[k][1].items() if n[0] in "NO"]
    pnx = np.array([p[0] for p in pn])
    lpol = [i for i, e in enumerate(lel) if e in ("N", "O")]
    npolar = int((np.linalg.norm(lxyz[lpol][:, None] - pnx[None], axis=2) <= 3.5).sum()) if lpol else 0
    lig = dict(challenge=chal, id=sid, n_heavy=len(lxyz), buried_frac=float((D.min(1) <= 4.5).mean()), n_polar=npolar,
               lig_Bz=float((lb.mean() - np.mean(list(bm.values()))) / (np.std(list(bm.values())) + 1e-9)), ca_core_fit=float(np.sqrt((dd[keep] ** 2).mean())),
               n_shared=len(shared), min_d_protein=float(D.min()), contacts=int((D <= 4.5).sum()))
    out = (rows, lig); pickle.dump(out, open(cf, "wb")); return out

def cyp_loader(oc):
    def f(tr):
        st = prep(gemmi.read_structure(str(CYP_SUB / f"{oc}.pdb"))); return chain_res(st[0]["A"])
    return f

_zip = None
def pxr_loader(sid):
    def f(tr):
        global _zip
        if _zip is None: _zip = zipfile.ZipFile(PXR_SUBZIP)
        ms = prep(gemmi.read_structure(_zip.read(f"{sid}.pdb").decode(), format=gemmi.CoorFormat.Pdb) if False else gemmi.read_pdb_string(_zip.read(f"{sid}.pdb").decode()))
        mr = chain_res(ms[0]["A"]); mp = map_numbering(mr, tr, al)
        return {mp[k]: v for k, v in mr.items() if k in mp}
    return f

if __name__ == "__main__":
    allrows, ligrows, failed = [], [], []
    pg = pd.read_csv(ROOT / "data/processed/postmortem/per_ligand.csv")
    for _, r in pg.iterrows():
        oc = r["id"]; chain, num = r.primary_copy[0], int(r.primary_copy[1:])
        try:
            rows, lig = one("CYP3A4", oc, CYP_TRUTH / f"{oc}.pdb", chain, num, cyp_loader(oc))
            allrows += rows; ligrows.append(lig)
        except Exception as ex:
            failed.append((oc, repr(ex)[:150])); print("FAIL", oc, repr(ex)[:150], flush=True)
    gts = sorted(p.stem for p in PXR_GT.glob("x*.pdb"))
    for k, sid in enumerate(gts):
        try:
            st = gemmi.read_structure(str(PXR_GT / f"{sid}.pdb"))
            tchain = next(c.name for c in st[0] if any(r.name == "LIG" for r in c))
            rows, lig = one("PXR", sid, PXR_GT / f"{sid}.pdb", tchain, None, pxr_loader(sid))
            allrows += rows; ligrows.append(lig)
        except Exception as ex:
            failed.append((sid, repr(ex)[:150])); print("FAIL", sid, repr(ex)[:150], flush=True)
        if k % 40 == 0: print(k, flush=True)
    pd.DataFrame(allrows).round(3).to_csv(SC / "residues_geom_all.csv", index=False)
    pd.DataFrame(ligrows).round(3).to_csv(OUT / "ligand_geom.csv", index=False)
    pd.DataFrame(failed, columns=["id", "error"]).to_csv(OUT / "geom_failed.csv", index=False)
    print("rows", len(allrows), "lig", len(ligrows), "failed", len(failed))
