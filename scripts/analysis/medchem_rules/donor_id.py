"""Which candidate donor actually coordinates?  Tests the 'unhindered N wins' rule on crystal truth.

For each validation ligand whose crystal pose has an atom within 2.6 A of Fe (first observation),
list every 2D aromatic-N donor candidate (coordinate-order mol, so indices are xyz rows) and ask:
 (a) is the coordinating atom among them,  (b) is it rank-1 under the shipped prior,
 (c) is it rank-1 under an 'unhindered first' ordering  (alpha_subst asc, then shipped prior desc).
Also: for ligands whose candidates are ALL alpha-hindered, how often does the ligand coordinate?
"""
import importlib.util
import warnings
import numpy as np
import pandas as pd
from mcr_common import *
from gate import frame_of, to_frame, ft

warnings.filterwarnings("ignore")
strata = pd.read_csv(OUT / "ligand_strata.csv")
strata = strata[strata.set == "val"].set_index("id")
atoms = pd.read_parquet(REPO / "data/processed/p450_universe/p450_atoms.parquet")
rows = []
for lid, s in strata.iterrows():
    sub = atoms[(atoms.pdb == s.pdb) & (atoms.lig == lid)].sort_values(["chain", "seqid"])
    if not len(sub):
        continue
    r = next(sub.itertuples())
    xyz_raw = np.frombuffer(r.xyz, np.float32).reshape(-1, 3).astype(float)
    elems = [e for e in r.elems.split(",") if e]
    fe, R = frame_of(r)
    mol, why = ft._mol_from_3d(xyz_raw, elems, s.smiles)
    if mol is None:
        continue
    xyz = to_frame(xyz_raw, fe, R)
    d = np.linalg.norm(xyz, axis=1)
    near = int(np.argmin(d))
    cands = [c for c in coordinating_atoms(mol, top_k=20) if c.aromatic]
    for c in cands:
        c.a = alpha_subst(mol, c.atom_idx)
    coordinates = d[near] <= 2.6
    rec = dict(id=lid, stratum=s.stratum, coordinates=bool(coordinates), nearest_elem=elems[near], d_nearest=round(d[near], 2),
               n_cand=len(cands), min_alpha=min([c.a for c in cands], default=-1))
    if coordinates and cands:
        idxs = [c.atom_idx for c in cands]
        rec["in_cands"] = near in idxs
        rec["rank1_shipped"] = bool(cands[0].atom_idx == near)
        un = sorted(cands, key=lambda c: (c.a, -c.score))
        rec["rank1_unhindered_first"] = bool(un[0].atom_idx == near)
        rec["coord_atom_alpha"] = next((c.a for c in cands if c.atom_idx == near), -1)
        rec["multi"] = len(cands) > 1
    rows.append(rec)
df = pd.DataFrame(rows)
df.to_csv(OUT / "donor_id.csv", index=False)
c = df[df.coordinates]
print("coordinating ligands:", len(c), " nearest atom element:", c.nearest_elem.value_counts().to_dict())
cc = c[c.n_cand > 0]
print("with >=1 aromatic-N candidate:", len(cc), " coordinating atom among candidates:", int(cc.in_cands.sum()))
print("rank1 shipped:", int(cc.rank1_shipped.sum()), "/", len(cc), "  rank1 unhindered-first:", int(cc.rank1_unhindered_first.sum()), "/", len(cc))
m = cc[cc.multi]
print("multi-candidate ligands:", len(m), " shipped rank1:", int(m.rank1_shipped.sum()), " unhindered-first rank1:", int(m.rank1_unhindered_first.sum()))
print("alpha-subst of coordinating atom:", cc.coord_atom_alpha.value_counts().to_dict())
al = df[df.n_cand > 0].copy()
al["all_hindered"] = al.min_alpha >= 1
print("ligands with candidates where ALL are alpha-hindered:", int(al.all_hindered.sum()), " of which coordinate:", int(al[al.all_hindered].coordinates.sum()))
print("ligands with an unhindered candidate:", int((~al.all_hindered).sum()), " coordinate:", int(al[~al.all_hindered].coordinates.sum()))
print("non-coordinating-with-unhindered-candidate:", al[(~al.all_hindered) & (~al.coordinates)][["id", "d_nearest", "n_cand"]].to_string())
