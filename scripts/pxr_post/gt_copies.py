"""GT-internal heterogeneity: superpose crystal chain B onto A (pocket CA) and compare the two independent ligand copies (same atom names).
Also map every GT ligand to a site: centroid in a common frame (chain A of x00011-1 as reference after CA superposition on all residues)."""
import warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, gemmi
from pathlib import Path
D = Path("D:/cyp_scratch/pxr_post"); man = pd.read_csv(D / "manifest.csv").drop_duplicates("sid")
def kabsch(A, B):
    ca, cb = A.mean(0), B.mean(0); H = (A - ca).T @ (B - cb); U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T)); R = Vt.T @ np.diag([1, 1, d]) @ U.T; return R, cb - R @ ca
def chain_ca(ch): return {r.seqid.num: np.array(r["CA"][0].pos.tolist()) for r in ch if "CA" in [a.name for a in r]}
ref = None; rows = []
for sid in man.sid:
    st = gemmi.read_structure(str(D / "gt" / f"{sid}.pdb")); md = st[0]
    cas = {c.name: chain_ca(c) for c in md}
    ligs = {c.name: [r for r in c if r.name == "LIG"] for c in md}
    if ref is None: ref = cas["A"]
    com = sorted(set(ref) & set(cas["A"]))
    R, t = kabsch(np.array([cas["A"][k] for k in com]), np.array([ref[k] for k in com]))
    cen = {}
    for cn, L in ligs.items():
        for i, r in enumerate(L):
            x = np.array([a.pos.tolist() for a in r]); 
            Rc, tc = (R, t) if cn == "A" else (None, None)
            if cn == "B":
                comb = sorted(set(cas["A"]) & set(cas["B"])); RB, tB = kabsch(np.array([cas["B"][k] for k in comb]), np.array([cas["A"][k] for k in comb])); x = x @ RB.T + tB; x = x @ R.T + t
            else: x = x @ R.T + t
            cen[(cn, i)] = (x.mean(0), {a.name + str(a.altloc): xi for a, xi in zip(r, x)}, len(r))
    rec = dict(sid=sid, n_copies=len(cen))
    ks = list(cen)
    if len(ks) >= 2:
        a, b = cen[ks[0]], cen[ks[-1]]
        com_atoms = sorted(set(a[1]) & set(b[1]))
        if com_atoms: rec["copyAB_rmsd"] = float(np.sqrt(np.mean([np.sum((a[1][k] - b[1][k]) ** 2) for k in com_atoms]))); rec["copyAB_cent"] = float(np.linalg.norm(a[0] - b[0]))
    if ks: rec["cx"], rec["cy"], rec["cz"] = cen[ks[0]][0]
    rows.append(rec)
d = pd.DataFrame(rows).merge(man[["sid", "population", "heavy"]], on="sid"); d.to_csv("data/processed/pxr_post/gt_copies.csv", index=False)
print(d.copyAB_rmsd.describe()); print((d.copyAB_rmsd > 2).sum(), "of", d.copyAB_rmsd.notna().sum(), "have A/B copy RMSD > 2 A (in a common pocket frame)")
print(d.groupby("population").copyAB_rmsd.median())
from scipy.cluster.hierarchy import fcluster, linkage
X = d[["cx", "cy", "cz"]].dropna().values; lab = fcluster(linkage(X, "average"), 6.0, "distance"); print("site clusters (6A):", np.bincount(lab)[1:])
d.loc[d[["cx"]].notna().values.ravel(), "site"] = lab; d.to_csv("data/processed/pxr_post/gt_copies.csv", index=False)
print(d.groupby(["site", "population"]).size().unstack(fill_value=0))
