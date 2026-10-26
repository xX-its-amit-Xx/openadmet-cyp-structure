"""T9 activity-structure bridge on the 87 validation ligands (PREREG_inductive_bias_sweep). READ ONLY on the sibling repo.
Only the four TRAIN csvs are opened; the TEST-BLINDED file is never touched."""
import json
from pathlib import Path
import numpy as np, pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import inchi
from rdkit.Chem.MolStandardize import rdMolStandardize
from scipy import stats
RDLogger.DisableLog("rdApp.*")
ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT.parent / "OpenADMET-cyp-challenge/data/raw"
OUT = ROOT / "data/processed/sweep"
FILES = {"inh": "cyp-challenge-TRAIN_inhibition.csv", "tdi": "cyp-challenge-TRAIN_TDI.csv",
         "single": "cyp-challenge-single-concentration-TRAIN.csv", "emax": "cyp-challenge-TRAIN_Emax.csv"}
lc, un, te = (rdMolStandardize.LargestFragmentChooser(), rdMolStandardize.Uncharger(), rdMolStandardize.TautomerEnumerator())
def keys(smi):
    m = Chem.MolFromSmiles(smi)
    if m is None: return None, None, None
    try:
        m = un.uncharge(lc.choose(rdMolStandardize.Cleanup(m)))
    except Exception: pass
    full = inchi.MolToInchiKey(m)
    m2 = Chem.Mol(m); Chem.RemoveStereochemistry(m2)
    flat = inchi.MolToInchiKey(m2)
    return full, flat, m.GetNumHeavyAtoms()
val = pd.read_csv(ROOT / "data/processed/validation_ligands.csv")
k = val.smiles.map(keys)
val["ik_full"] = [a for a,_,_ in k]; val["ik_flat"] = [b for _,b,_ in k]; val["hac"] = [c for _,_,c in k]
dfs = {}
for n, f in FILES.items():
    d = pd.read_csv(RAW / f)
    kk = d.SMILES.drop_duplicates().map(keys)
    mp = dict(zip(d.SMILES.drop_duplicates(), kk))
    d["ik_full"] = d.SMILES.map(lambda s: mp[s][0]); d["ik_flat"] = d.SMILES.map(lambda s: mp[s][1])
    dfs[n] = d
def match_report(col):
    r = {}
    for n, d in dfs.items():
        r[n] = int(val[col].isin(set(d[col].dropna())).sum())
    allset = set().union(*[set(d[col].dropna()) for d in dfs.values()])
    r["any"] = int(val[col].isin(allset).sum())
    return r
rep = {"full": match_report("ik_full"), "flat": match_report("ik_flat"), "n_val": len(val)}
print(json.dumps(rep, indent=1))
# Gate G0 (frozen): >= 30 matched ligands, else NOT TESTABLE and stop (no correlations computed)
G0 = rep["flat"]["any"] >= 30 and rep["full"]["any"] >= 30
matched = val[val.ik_flat.isin(set().union(*[set(d.ik_flat.dropna()) for d in dfs.values()]))][["id","smiles","cls"]]
matched.to_csv(OUT / "t9_matched_ligands.csv", index=False)
json.dump({"match": rep, "G0_pass_(>=30)": bool(G0), "matched_ids": matched.id.tolist()}, open(OUT / "t9_summary.json", "w"), indent=1)
print("G0", "PASS" if G0 else "FAIL - NOT TESTABLE (data absence); stopping", matched.id.tolist())
if not G0:
    raise SystemExit(0)
# per-ligand activity (flat key = second pass, superset; also record full)
def agg(col):
    out = pd.DataFrame({"ik": val[col]})
    d = dfs["inh"]; g = d.groupby(col)["CYP3A4_pIC50_direct_inhibition"].mean()
    out["pIC50_inh"] = val[col].map(g)
    d = dfs["tdi"]; g = d.groupby(col)["CYP3A4_pIC50_TDI_condition"].mean(); out["pIC50_tdi"] = val[col].map(g)
    g = d.groupby(col)["CYP3A4_is_TDI"].apply(lambda s: float(s.astype(str).str.lower().eq("true").any()) if s.notna().any() else np.nan); out["is_tdi"] = val[col].map(g)
    d = dfs["emax"]; g = d.groupby(col)["CYP3A4_EmaxVsPosCtrl_TDI_condition"].mean(); out["emax"] = val[col].map(g)
    d = dfs["single"]; d = d[d.enzyme == "CYP3A4"]; g = d.groupby(col)["log2fc_estimate"].mean(); out["log2fc_single"] = val[col].map(g)
    return out
res = {"match": rep}
sc = pd.read_csv(ROOT / "data/processed/binding_mode_per_ligand_cyp3a4.csv").rename(columns={"ligand": "id"})
ps = pd.read_csv(ROOT / "data/processed/poses_scored_val87b.csv")
ps = ps[ps.arm == "unsteered"] if "unsteered" in set(ps.arm) else ps
pm = ps.groupby("ligand").lddt_pli.agg(pool_mean="mean").reset_index().rename(columns={"ligand": "id"})
res["pool_arms"] = sorted(set(pd.read_csv(ROOT/"data/processed/poses_scored_val87b.csv").arm))
base = val[["id","cls","hac"]].merge(sc[["id","oracle","selected","headroom","crystal_mode"]], on="id").merge(pm, on="id")
base["typeII"] = base.cls.str.contains("type_II", case=False).astype(float)
res["classes"] = base.cls.value_counts().to_dict()
def rank(x): return pd.Series(x).rank().values
def partial(x, y, Z):
    Z = np.column_stack([np.ones(len(x))] + [rank(z) for z in Z])
    rx = rank(x) - Z @ np.linalg.lstsq(Z, rank(x), rcond=None)[0]
    ry = rank(y) - Z @ np.linalg.lstsq(Z, rank(y), rcond=None)[0]
    r = np.corrcoef(rx, ry)[0,1]; n = len(x); df = n - 2 - (Z.shape[1]-1)
    t = r*np.sqrt(df/(1-r*r)); p = 2*stats.t.sf(abs(t), df)
    return float(r), float(p)
tables = []
for col in ("ik_full", "ik_flat"):
    a = agg(col); a["id"] = val.id.values
    d = base.merge(a, on="id")
    res[f"n_{col}_inh"] = int(d.pIC50_inh.notna().sum())
    if col == "ik_flat": d.to_csv(OUT / "t9_matched_flat.csv", index=False)
    for act in ["pIC50_inh","pIC50_tdi","is_tdi","emax","log2fc_single"]:
        sub = d[d[act].notna()]
        n = len(sub)
        for tgt in ["selected","oracle","pool_mean","typeII"]:
            if n < 5 or sub[act].nunique() < 2: continue
            rho, p = stats.spearmanr(sub[act], sub[tgt])
            row = dict(key=col, activity=act, target=tgt, n=n, rho=rho, p=p, partial_rho=np.nan, partial_p=np.nan)
            if tgt != "typeII" and n >= 10:
                row["partial_rho"], row["partial_p"] = partial(sub[act].values, sub[tgt].values, [sub.typeII.values, sub.hac.values])
            tables.append(row)
T = pd.DataFrame(tables); T.to_csv(OUT / "t9_correlations.csv", index=False)
pd.set_option("display.width", 200)
print(T.round(4).to_string())
json.dump(res, open(OUT / "t9_summary.json", "w"), indent=1, default=str)
print(json.dumps(res, indent=1, default=str))
