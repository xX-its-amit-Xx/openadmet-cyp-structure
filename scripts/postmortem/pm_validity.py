"""Step 2: validity check. Score the 20 SUBMITTED poses (03_drop_pbfilter.zip) against the released truth
under several chain/copy conventions; the board says 0.4326 +- 0.0488 (mean, SE).
    python -P scripts/postmortem/pm_validity.py"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from pm_core import *
import pandas as pd

rows = []
for oc in IDS:
    copies = load_truth(oc)
    mdl = P.load_structure(SUB / f"{oc}.pdb", ligand_code="LIG")
    sc = score_all(mdl, copies)
    rec = dict(id=oc, n_copies=len(copies))
    for k, (l, b, lp, ok) in sc.items():
        rec[f"lddt_{k}"] = l; rec[f"bisy_{k}"] = b
    rec["copies"] = ";".join(f"{c.name}:fe{c.dmin_fe:.1f}" for c in copies)
    # conventions
    L = {c.name: sc[c.name][0] for c in copies}; B = {c.name: sc[c.name][1] for c in copies}
    rec["best_any"] = np.nanmax(list(L.values()))
    heme_site = [c.name for c in copies if c.dmin_fe < 8]
    rec["best_hemesite"] = np.nanmax([L[n] for n in heme_site]) if heme_site else float("nan")
    chA = [c.name for c in copies if c.chain == "A"]
    rec["chainA_best"] = np.nanmax([L[n] for n in chA])
    rec["mean_all"] = np.nanmean(list(L.values()))
    rec["bisy_best_any"] = np.nanmin(list(B.values()))
    rows.append(rec); print(oc, round(rec["best_any"], 4), round(rec["best_hemesite"], 4), round(rec["chainA_best"], 4), flush=True)
d = pd.DataFrame(rows); d.to_csv("D:/cyp_scratch/pm/validity_raw.csv", index=False)
for c in ["best_any", "best_hemesite", "chainA_best", "mean_all"]:
    v = d[c].dropna(); print(c, "n", len(v), "mean %.4f SE %.4f" % (v.mean(), v.std(ddof=1) / len(v) ** .5))
print("bisy mean", d.bisy_best_any.mean())
