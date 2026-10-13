"""Q1: per-tier ceilings.  Joins final submission, 13-model pool oracle, per-engine means, pool threshold coverage and the crystal-copy reproducibility ceiling.
Outputs data/processed/pxr_post/potency_master.csv, potency_tier_summary.csv, potency_engine_by_tier.csv.   Run after potency_truth.py.  Post-hoc, descriptive."""
from potency_common import *
D = master()
pool = pd.read_csv(OUT / "pool_scores.csv"); pool = pool[~pool.model.isin(EXCL)]
pv = pool.pivot(index="sid", columns="model", values="lddt_pli")
D = D.set_index("sid")
D["oracle13"] = pv.max(1); D["best_engine"] = pv.idxmax(1); D["n_engines"] = pv.notna().sum(1)
D["pool_mean"] = pv.mean(1); D["pool_median"] = pv.median(1)
for th in (0.7, 0.8, 0.9): D[f"pool_ge{th}"] = (D.oracle13 >= th).astype(int); D[f"final_ge{th}"] = (D.final >= th).astype(int)
# fraction of engine poses >= 0.9 per ligand ("how many of the 13 find it")
D["frac_poses_ge0.9"] = (pv >= 0.9).sum(1) / pv.notna().sum(1)
T = pd.read_csv(OUT / "potency_truth.csv").set_index("sid")
D["x_AB"] = T.x_AB; D["x_BA"] = T.x_BA; D["x_mean"] = T[["x_AB", "x_BA"]].mean(1); D["x_max"] = T[["x_AB", "x_BA"]].max(1); D["x_min"] = T[["x_AB", "x_BA"]].min(1)
D["copy_rmsd"] = T.copy_rmsd_pocket; D["n_copies_lig"] = T.have.fillna("").str.len(); D["res"] = T.res
D["selection_gap"] = (D.oracle13 - D.final)
D.to_csv(OUT / "potency_master.csv")
rows = []
def ci(x, f=np.mean): m, lo, hi = boot_ci(x, f); return f"{m:.3f} [{lo:.3f},{hi:.3f}]"
for tr in TIERS + ["ALL"]:
    s = D if tr == "ALL" else D[D.tier == tr]
    r = dict(tier=tr, n=len(s), final=ci(s.final), oracle13=ci(s.oracle13), pool_mean=ci(s.pool_mean), sel_gap=ci(s.selection_gap))
    for th in (0.7, 0.8, 0.9): r[f"pool>={th}"] = ci(s[f"pool_ge{th}"]); r[f"final>={th}"] = ci(s[f"final_ge{th}"])
    c = s.dropna(subset=["x_mean"]); r["n_both_copies"] = len(c); r["xcopy_mean"] = ci(c.x_mean) if len(c) else ""; r["xcopy>=0.9"] = ci((c.x_mean >= 0.9).astype(int)) if len(c) else ""
    r["xcopy_max>=0.9"] = ci((c.x_max >= 0.9).astype(int)) if len(c) else ""; r["xcopy_min>=0.9"] = ci((c.x_min >= 0.9).astype(int)) if len(c) else ""
    r["median_copy_rmsd"] = float(c.copy_rmsd.median()) if len(c) else np.nan
    rows.append(r)
pd.DataFrame(rows).T.to_csv(OUT / "potency_tier_summary.csv", header=False)
print(pd.DataFrame(rows).T.to_string())
# engines by tier (mean over the ligands each engine covers)
er = []
for tr in TIERS + ["ALL"]:
    ids = D.index if tr == "ALL" else D.index[D.tier == tr]
    sub = pv.loc[pv.index.isin(ids)]
    for m in sub.columns:
        v = sub[m].dropna()
        if len(v): er.append(dict(tier=tr, engine=m, n=len(v), mean=v.mean(), ge0_9=(v >= 0.9).mean()))
E = pd.DataFrame(er); E.to_csv(OUT / "potency_engine_by_tier.csv", index=False)
for tr in TIERS + ["ALL"]:
    e = E[E.tier == tr].sort_values("mean", ascending=False).head(4); print(tr, [(r.engine, r.n, round(r["mean"], 3)) for _, r in e.iterrows()])
    e = E[(E.tier == tr) & (E.n >= 0.9 * len(D.index if tr == "ALL" else D.index[D.tier == tr]))].sort_values("mean", ascending=False).head(1); print("   full-coverage best:", [(r.engine, r.n, round(r["mean"], 3)) for _, r in e.iterrows()])
