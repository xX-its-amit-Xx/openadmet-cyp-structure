"""Aggregate the analog-transfer runs.  Writes potency_transfer_ligands.csv (one row per ligand x variant) and prints tier / MCS-bin tables.
Definitions: top template = largest MCS (ties: Morgan Tanimoto); its pose = clash-then-energy pick of 50 conformers, scored vs the better truth chain ('mcs_sel');
'tmpl_oracle' = best of the top-K=3 templates' picked poses; 'conf_oracle' = best of the 12 lowest-clash conformers of the best template (diagnostic upper bound).
'transferable' = top template MCS >= 8 heavy atoms.  'strict' removes templates that are the SAME compound (MCS == both molecules)."""
from potency_common import *
import json
D = pd.read_csv(OUT / "potency_master.csv").set_index("sid")
rows = []
for sid in D.index:
    f = CACHE / f"pose_{sid}.json"
    if not f.exists(): continue
    R = json.load(open(f)); mcs = {r["T"]: r for r in json.load(open(CACHE / f"mcs_{sid}.json"))}
    for v in "ABC":
        Ts = R["sel"][v]
        def sc(T, key):
            ch = R["pairs"][T]["chains"]; vals = [c[key]["score"] for c in ch.values() if isinstance(c, dict) and key in c and c[key]["score"] == c[key]["score"]]
            return max(vals) if vals else np.nan
        for strict in (False, True):
            use = [T for T in Ts if not (strict and R["pairs"][T]["identical"])]
            if not use: continue
            top = use[0]; p = R["pairs"][top]
            rec = dict(sid=sid, variant=v, strict=strict, top=top, mcs_n=p["mcs_n"], tani=p["tani"], identical=p["identical"], heavy=D.loc[sid, "heavy"],
                       same_series=D.loc[top, "series"] == D.loc[sid, "series"], top_tier=D.loc[top, "tier"], transferable=p["mcs_n"] >= 8)
            rec["mcs_frac"] = rec["mcs_n"] / rec["heavy"]
            rec["mcs_sel"] = sc(top, "sel") if rec["transferable"] else np.nan
            rec["conf_oracle_top"] = sc(top, "best") if rec["transferable"] else np.nan
            tv = [sc(T, "sel") for T in use if R["pairs"][T]["mcs_n"] >= 8]; tb = [sc(T, "best") for T in use if R["pairs"][T]["mcs_n"] >= 8]
            rec["tmpl_oracle"] = np.nanmax(tv) if len(tv) and not np.all(np.isnan(tv)) else np.nan
            rec["conf_oracle"] = np.nanmax(tb) if len(tb) and not np.all(np.isnan(tb)) else np.nan
            rec["n_templates_scored"] = len(tv)
            rows.append(rec)
X = pd.DataFrame(rows).join(D[["tier", "population", "pEC50", "final", "oracle13", "x_mean"]], on="sid")
X["union_pool_mcs"] = X[["oracle13", "mcs_sel"]].max(axis=1); X["union_pool_tmpl"] = X[["oracle13", "tmpl_oracle"]].max(axis=1); X["union_pool_conf"] = X[["oracle13", "conf_oracle"]].max(axis=1)
X.to_csv(OUT / "potency_transfer_ligands.csv", index=False)
def ci(x, f=np.mean):
    x = np.asarray(x, float); x = x[~np.isnan(x)]
    if len(x) == 0: return "n/a"
    m, lo, hi = boot_ci(x, f, 2000); return f"{m:.3f} [{lo:.3f},{hi:.3f}] (n={len(x)})"
pd.set_option("display.width", 250, "display.max_colwidth", 60)
print("ligands with runs:", X.sid.nunique())
for strict in (False, True):
    print(f"\n=== strict (drop same-compound templates) = {strict}")
    for v in "ABC":
        s = X[(X.variant == v) & (X.strict == strict)]
        print(f"-- variant {v}: coverage(top MCS>=8) {s.transferable.mean():.3f} ({int(s.transferable.sum())}/{len(s)}); median top MCS {s.mcs_n.median()}")
        for tr in TIERS + ["ALL"]:
            q = s if tr == "ALL" else s[s.tier == tr]; t = q[q.transferable]
            if len(q) == 0: continue
            print(f"   {tr:10s} n={len(q):3d} cover={q.transferable.mean():.2f} | mcs_sel {ci(t.mcs_sel)} | tmpl_oracle {ci(t.tmpl_oracle)} | conf_oracle {ci(t.conf_oracle)} | pool_oracle(same lig) {ci(t.oracle13)} | final {ci(t.final)} | union_pool_mcs {ci(t.union_pool_mcs)} | union_tmpl {ci(t.union_pool_tmpl)}")
            # whole-tier union (non-transferable keep the pool oracle)
            print(f"              whole-tier: union(pool,mcs_sel) {ci(q.union_pool_mcs)} | union(pool,tmpl_oracle) {ci(q.union_pool_tmpl)} | frac>=0.9: mcs_sel {ci((t.mcs_sel>=0.9).astype(float))} tmpl_oracle {ci((t.tmpl_oracle>=0.9).astype(float))} union {(q.union_pool_tmpl>=0.9).mean():.3f} pool {(q.oracle13>=0.9).mean():.3f}")
s = X[(X.variant == "C") & (X.strict == True) & X.transferable].copy()
s["bin"] = pd.cut(s.mcs_n, [7, 11, 15, 19, 99], labels=["8-11", "12-15", "16-19", "20+"])
print("\nvariant C strict: score by top-MCS bin"); print(s.groupby("bin").agg(n=("sid", "size"), mcs_sel=("mcs_sel", "mean"), tmpl_oracle=("tmpl_oracle", "mean"), pool=("oracle13", "mean"), frac_cov=("mcs_frac", "mean")).round(3))
print("same-series top template vs not:"); print(s.groupby("same_series").agg(n=("sid", "size"), mcs_sel=("mcs_sel", "mean"), tmpl_oracle=("tmpl_oracle", "mean"), pool=("oracle13", "mean")).round(3))
from scipy.stats import spearmanr
d = s.dropna(subset=["mcs_sel"]); print("spearman(mcs_n, mcs_sel)", spearmanr(d.mcs_n, d.mcs_sel), "spearman(mcs_frac, mcs_sel)", spearmanr(d.mcs_frac, d.mcs_sel))
