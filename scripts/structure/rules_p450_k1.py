"""K1 (truth gate) of PREREG_rules_on_p450_universe.md -- crystals only, no pose files.
For each frozen rule, how often does the TRUE crystal ligand satisfy it in its own predicted stratum, versus a random rigid rotation about Fe?
Discovery set = pairs whose UniProt != P08684 (CYP3A4 held out). Strata come from 2D only (describe()['donor_class'] == 'unhindered' => predicted Type II).
"""
import sys, json
for p in ("scripts/analysis/medchem_rules", "scripts/structure", "src"): sys.path.insert(0, p)
import numpy as np, pandas as pd
from rdkit import Chem
from rdkit import RDLogger; RDLogger.DisableLog("rdApp.*")
import mcr_common as M
from fragment_transfer import _mol_from_3d

D = "data/processed/p450_universe/"
rng = np.random.default_rng(20261008)
cof = pd.read_csv(D + "p450_cofold_set.csv"); atoms = pd.read_parquet(D + "p450_atoms.parquet")
scored = pd.read_csv(D + "p450_poses_scored.csv"); pairs = scored.drop_duplicates("pair")[["pair", "pdb", "ligand", "uniprot", "coordinated"]]
pairs = pairs[pairs.uniprot != "P08684"]
smi = {(r.pdb.upper(), r.id): r.smiles for r in cof.itertuples()}
first = atoms.drop_duplicates(["pdb", "lig"]).set_index(["pdb", "lig"])

def frame_xyz(r):
    xyz = np.frombuffer(r.xyz, np.float32).reshape(-1, 3).astype(float); fe = np.frombuffer(r.fe, np.float32).astype(float)
    z = np.frombuffer(r.normal, np.float32).astype(float); x = np.frombuffer(r.xaxis, np.float32).astype(float)
    z /= np.linalg.norm(z); x = x - z * (x @ z); x /= np.linalg.norm(x); y = np.cross(z, x)
    return (xyz - fe) @ np.vstack([x, y, z]).T, [e for e in r.elems.split(",") if e]

def rand_rot():
    q = rng.standard_normal(4); q /= np.linalg.norm(q); a, b, c, d = q
    return np.array([[a*a+b*b-c*c-d*d, 2*(b*c-a*d), 2*(b*d+a*c)], [2*(b*c+a*d), a*a-b*b+c*c-d*d, 2*(c*d-a*b)], [2*(b*d-a*c), 2*(c*d+a*b), a*a-b*b-c*c+d*d]])

def feats(P, elems, site_idx):
    """frozen rule predicates on ligand coords P in the heme frame (Fe at origin); returns dict of bools/None"""
    dist = np.linalg.norm(P, axis=1); out = {}
    ni = [i for i, e in enumerate(elems) if e.upper() == "N"]
    out["PC"] = bool(ni and 1.9 <= dist[ni].min() <= 2.6)
    out["T1"] = bool(3.0 <= dist.min() <= 6.0)
    out["T2"] = bool(site_idx and 3.0 <= dist[site_idx].min() <= 6.5)
    cen = P.mean(axis=0); out["C2"] = bool(np.cos(np.arctan2(cen[1], cen[0])) >= np.cos(np.radians(45)))
    return out

rows = []; fails = {}
for pr in pairs.itertuples():
    key = (pr.pdb.upper(), pr.ligand)
    if key not in first.index or key not in smi: fails["no-crystal-or-smiles"] = fails.get("no-crystal-or-smiles", 0) + 1; continue
    r = first.loc[key]; P, elems = frame_xyz(r)
    if len(P) != len(elems): fails["len"] = fails.get("len", 0) + 1; continue
    mol, why = _mol_from_3d(P, elems, smi[key])
    site = []
    if mol is not None:
        t = M.som_tiers(mol); best = min(t.values()) if t else None
        if best is not None and best <= 2: site = [i for i, v in t.items() if v == best]
    else: fails[why] = fails.get(why, 0) + 1
    rec = M.describe(smi[key]); typeII = rec["donor_class"] == "unhindered"
    truth = feats(P, elems, site)
    null = {k: 0.0 for k in truth}; NR = 300
    cen0 = P.mean(axis=0)
    for _ in range(NR):
        R = rand_rot()
        f_fe = feats(P @ R.T, elems, site)                     # rotation about Fe: valid only for the azimuth rule C2
        f_cen = feats((P - cen0) @ R.T + cen0, elems, site)    # rotation about the ligand's own centroid: valid for the distance-window rules (A1)
        for k in null: null[k] += float(f_fe[k] if k == "C2" else f_cen[k]) / NR
    rows.append({"pair": pr.pair, "uniprot": pr.uniprot, "truth_coordinated": bool(pr.coordinated), "pred_typeII": bool(typeII), "has_site": bool(site),
                 **{f"holds_{k}": v for k, v in truth.items()}, **{f"null_{k}": v for k, v in null.items()}})
df = pd.DataFrame(rows); df.to_csv("data/processed/rules_p450/k1_per_pair.csv", index=False)
strata = {"PC": df[df.pred_typeII], "C2": df[df.pred_typeII], "T1": df[~df.pred_typeII], "T2": df[(~df.pred_typeII) & df.has_site]}
res = {}
print(f"discovery pairs evaluated: {len(df)} of {len(pairs)} | failures: {fails}")
print(f"{'rule':4} {'stratum n':>9} {'holds':>7} {'chance':>7} {'margin':>7}  K1(>=60% & margin>=20pt)")
for k, g in strata.items():
    h = g[f"holds_{k}"].mean(); c = g[f"null_{k}"].mean(); ok = (h >= 0.60) and (h - c >= 0.20)
    res[k] = {"n": int(len(g)), "holds": round(float(h), 3), "chance": round(float(c), 3), "margin": round(float(h - c), 3), "K1_pass": bool(ok)}
    print(f"{k:4} {len(g):9d} {h:7.1%} {c:7.1%} {h-c:+7.1%}  {'PASS' if ok else 'FAIL'}")
print("\ndiagnostic: stratum agreement with truth:", pd.crosstab(df.pred_typeII, df.truth_coordinated).to_dict())
json.dump(res, open("data/processed/rules_p450/k1_summary.json", "w"), indent=1)
