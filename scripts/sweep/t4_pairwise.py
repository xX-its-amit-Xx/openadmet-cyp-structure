"""T4 stage 1-2: rebuild the independent reference poses per ligand (verified against the frozen
reference_set_cyp3a4.npz), then compute the pairwise LDDT-PLI matrix
   U[i, r] = lddt_pli(model = Boltz pose i, ref = reference pose r)   (reference = pseudo-truth)
for the val87b UNSTEERED pool. Atom mapping: P.best_ligand_mapping(smiles, model, ref) exactly as in
scripts/engines/score_engine.py. Pairs whose mapping is None (composition mismatch) are NaN and counted.
Per-ligand results are cached on disk (resumable). Validation ligands only.
    python scripts/sweep/t4_pairwise.py [--workers 12]
"""
import argparse, re, sys, pickle
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src"))
POOL = Path("D:/cyp_scratch/val87b_unsteered")
REFDIR = Path("D:/cyp_scratch/op1_ref")          # pulled from onedrive:rclone-offload/cyp-structure/pool/op1 (s0 files only)
ENGINES = ["protenix", "protenix_v2"]
CACHE = Path("C:/Temp/cyp_t4_cache"); CACHE.mkdir(parents=True, exist_ok=True)
OUT = ROOT / "data/processed/sweep"; OUT.mkdir(parents=True, exist_ok=True)
FN = re.compile(r"(.+)__r(\d+)s(\d+)\.cif$")


def work(lig):
    from cypstruct import pose as P, xengine as X
    from rdkit import RDLogger; RDLogger.DisableLog("rdApp.*")
    cf = CACHE / f"{lig}.pkl"
    if cf.exists():
        return pickle.load(open(cf, "rb"))
    val = pd.read_csv(ROOT / "data/processed/validation_ligands.csv").set_index("id")
    smiles = val.loc[lig, "smiles"]
    frozen = X.load_reference(ROOT / "data/processed/reference_set_cyp3a4.npz")[lig]
    # --- references: one pose per (engine, replicate), first file by sorted name, dedupe tol 0.05 in heme frame
    picked = {}
    for eng in ENGINES:
        for f in sorted((REFDIR / eng).glob(f"{lig}__r*s*.cif")):
            m = FN.match(f.name)
            if m is None or m.group(1) != lig: continue
            picked.setdefault((eng, int(m.group(2))), f)
    keep, keepf = [], []
    for key, f in picked.items():
        try:
            c = P.load_structure(f); v = X.in_heme_frame(c)
        except Exception:
            continue
        if v is None: continue
        if any(len(q) == len(v) and float(np.abs(q - v).max()) < 0.05 for q in keep): continue
        keep.append(v); keepf.append((key, f, c))
    n_match = 0
    for v in keep:
        if any(len(q) == len(v) and float(np.abs(q - v).max()) < 1e-3 for q in frozen): n_match += 1
    refcheck = dict(n_rebuilt=len(keep), n_frozen=len(frozen), n_rebuilt_in_frozen=n_match)
    # --- Boltz pool
    d = POOL / f"{lig}__unsteered__s1"
    models = {}
    for f in sorted(d.glob("input_model_*.cif")):
        models[f.stem] = P.load_structure(f)
    rows = []
    for s, mc in models.items():
        for (key, f, rc) in keepf:
            try:
                perm = P.best_ligand_mapping(smiles, mc, rc)
                v = float("nan") if perm is None else float(P.lddt_pli(mc, rc, lig_perm=perm))
            except Exception as e:
                v = float("nan"); perm = None
            rows.append(dict(ligand=lig, sample=s, ref=f"{key[0]}_r{key[1]}", lddt_vs_ref=v, perm_none=perm is None))
    res = dict(ligand=lig, refcheck=refcheck, rows=rows)
    pickle.dump(res, open(cf, "wb")); return res


if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--workers", type=int, default=12); ap.add_argument("--only", nargs="*"); a = ap.parse_args()
    ligs = sorted(pd.read_csv(ROOT / "data/processed/validation_ligands.csv").id.astype(str))
    if a.only: ligs = a.only
    with ProcessPoolExecutor(a.workers) as ex:
        res = list(ex.map(work, ligs))
    df = pd.DataFrame([r for x in res for r in x["rows"]])
    rc = pd.DataFrame([dict(ligand=x["ligand"], **x["refcheck"]) for x in res])
    if not a.only:
        df.to_csv(OUT / "t4_pairwise_lddt.csv", index=False); rc.to_csv(OUT / "t4_refcheck.csv", index=False)
    print(rc.describe().T); print("rebuilt==frozen count:", int((rc.n_rebuilt == rc.n_frozen).sum()), "all rebuilt poses in frozen:", int((rc.n_rebuilt == rc.n_rebuilt_in_frozen).sum()), "of", len(rc))
    print("pairs", len(df), "perm None", int(df.perm_none.sum()), "NaN", int(df.lddt_vs_ref.isna().sum()))
