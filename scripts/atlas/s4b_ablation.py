"""W9 step 4b (POST-HOC, labelled; not in Amendment 3): residue-level LOCO ablations. Without truth B-factor, B-factor only, F/G-loop named region."""
import sys
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
exec(open(str(__import__("pathlib").Path(__file__).parent / "s4_loco.py")).read().split("run(\"residue\", R, RF")[0])
rows = []
for name, feats in (("all", RF), ("no_Bz", [f for f in RF if f != "Bz"]), ("Bz_only", ["Bz"]), ("no_Bz_no_d_lig", [f for f in RF if f not in ("Bz", "d_lig")])):
    for tr_c, te_c in (("PXR", "CYP3A4"), ("CYP3A4", "PXR")):
        tr = R[R.challenge == tr_c]; te = R[R.challenge == te_c].copy(); te["score"], _ = fit_pred(tr, te, feats, "hard")
        a = auc(te.hard.values, te.score.values); ci = boot_ci(te, "score", "hard", "id", 500); w = within_auc(te, "score", "hard", "id")[0]
        rows.append(dict(features=name, direction=f"{tr_c}->{te_c}", auc=round(a, 3), ci_lo=round(ci[0], 3), ci_hi=round(ci[1], 3), within_structure_auc=round(w, 3)))
D = pd.DataFrame(rows); D.to_csv(OUT / "loco_residue_ablation.csv", index=False); print(D.to_string())
