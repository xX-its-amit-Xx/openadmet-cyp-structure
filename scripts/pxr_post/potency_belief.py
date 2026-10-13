"""Test of the belief 'for potent compounds one can statistically reach 0.90-0.95': bootstrap CIs (ligands resampled) of every ceiling for the POTENT tier (and, for contrast, all tiers).
Writes data/processed/pxr_post/potency_belief.csv."""
from potency_common import *
D = pd.read_csv(OUT / "potency_master.csv").set_index("sid")
TX = pd.read_csv(OUT / "potency_transfer_ligands.csv"); TX = TX[TX.strict == True]
for v in "ABC":
    t = TX[TX.variant == v].set_index("sid"); D[f"tmpl_{v}"] = t.tmpl_oracle; D[f"mcs_{v}"] = t.mcs_sel; D[f"union_{v}"] = D[["oracle13", f"tmpl_{v}"]].max(axis=1); D[f"unionmcs_{v}"] = D[["oracle13", f"mcs_{v}"]].max(axis=1)
D["x_max_"] = D.x_max
rows = []
def add(tier, name, series, f=np.mean, note=""):
    s = D[series] if tier == "ALL" else D.loc[D.tier == tier, series]
    m, lo, hi = boot_ci(s.values, f, 4000); rows.append(dict(tier=tier, quantity=name, value=m, lo=lo, hi=hi, n=int(s.notna().sum()), note=note))
for tier in ("potent", "moderate", "weak", "no_record", "ALL"):
    add(tier, "final (submitted) mean", "final"); add(tier, "13-model pool oracle mean", "oracle13"); add(tier, "mean score of a random pool pose", "pool_mean")
    for th in (0.7, 0.8, 0.9):
        D[f"_p{th}"] = (D.oracle13 >= th).astype(float); D[f"_f{th}"] = (D.final >= th).astype(float); add(tier, f"frac pool oracle >= {th}", f"_p{th}"); add(tier, f"frac final >= {th}", f"_f{th}")
    add(tier, "crystal-copy reproducibility ceiling, mean LDDT-PLI of A->B and B->A (two-copy ligands)", "x_mean"); add(tier, "best-of-two-copies version (mean of max(A->B,B->A))", "x_max_")
    D["_xr"] = (D.x_mean >= 0.9).astype(float).where(D.x_mean.notna()); add(tier, "frac of two-copy ligands with reproducibility ceiling >= 0.9", "_xr")
    D["_xr95"] = (D.x_mean >= 0.95).astype(float).where(D.x_mean.notna()); add(tier, "frac of two-copy ligands with reproducibility ceiling >= 0.95", "_xr95")
    D["_xm"] = (D.x_max >= 0.9).astype(float).where(D.x_max.notna()); add(tier, "frac of two-copy ligands with best-of-two ceiling >= 0.9", "_xm")
    for v in "ABC":
        add(tier, f"transfer variant {v}: MCS-selected template mean", f"mcs_{v}"); add(tier, f"transfer variant {v}: best-of-top-3-templates mean (truth-oracle)", f"tmpl_{v}")
        add(tier, f"transfer variant {v}: union(pool oracle, best-template) mean", f"union_{v}")
        D[f"_u9{v}"] = (D[f"union_{v}"] >= 0.9).astype(float); add(tier, f"transfer variant {v}: frac union(pool, best-template) >= 0.9", f"_u9{v}")
        D[f"_t9{v}"] = (D[f"tmpl_{v}"] >= 0.9).astype(float).where(D[f"tmpl_{v}"].notna()); add(tier, f"transfer variant {v}: frac best-template alone >= 0.9", f"_t9{v}")
        D[f"_m9{v}"] = (D[f"mcs_{v}"] >= 0.9).astype(float).where(D[f"mcs_{v}"].notna()); add(tier, f"transfer variant {v}: frac MCS-selected template >= 0.9", f"_m9{v}")
    # joint: reachable under BOTH truth reproducibility and union-with-transfer
    D["_joint"] = ((D.x_mean >= 0.9) & (D.union_C >= 0.9)).astype(float).where(D.x_mean.notna()); add(tier, "frac two-copy ligands with reproducibility >=0.9 AND union(pool,transfer C) >=0.9", "_joint")
R = pd.DataFrame(rows); R.to_csv(OUT / "potency_belief.csv", index=False); pd.set_option("display.width", 250, "display.max_colwidth", 95)
print(R[R.tier == "potent"].round(3).to_string())
E = pd.read_csv(OUT / "potency_engine_by_tier.csv"); print(E[E.tier == "potent"].sort_values("mean", ascending=False).round(3).to_string())
