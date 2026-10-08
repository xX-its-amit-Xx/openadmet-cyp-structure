"""K0/K2 of PREREG_rules_on_p450_universe.md on extracted pose features. No fitted parameters.
rho = mean within-pair Spearman (informative pairs only: feature not constant); gain = mean over pairs of [mean lddt of argmax-feature poses (exact tie average) - mean lddt of all poses].
Null = random pose per pair, >=200,000 draws on THIS pair set. CI = cluster bootstrap over TARGETS (UniProt), 20,000 draws.
"""
import sys, glob, json
import numpy as np, pandas as pd
from scipy.stats import spearmanr
rng = np.random.default_rng(20261008)
frames = [pd.read_csv(f) for f in glob.glob("data/processed/rules_p450/pose_feats/*.csv") if len(open(f).read()) > 80]
D = pd.concat(frames, ignore_index=True)
n_before = len(D)
D = D.assign(_a=D.lddt_pli.round(6), _b=D.d_min.round(3), _c=D.d_N.round(3), _d=D.cos_az.round(4)).drop_duplicates(["pair", "_a", "_b", "_c", "_d"]).drop(columns=["_a", "_b", "_c", "_d"]).reset_index(drop=True)
print(f"AMENDMENT A2: collapsed exact duplicate poses within pair: {n_before} -> {len(D)} poses ({D.pair.nunique()} pairs, {len(D)/D.pair.nunique():.1f} distinct per pair)")
k = pd.read_csv("data/processed/rules_p450/k1_per_pair.csv")[["pair", "truth_coordinated"]]
D = D.merge(k, on="pair", how="left")
gap = D.groupby("pair").lddt_pli.agg(lambda x: x.max() - x.mean()); D["gap"] = D.pair.map(gap)
FEAT = {"PC": (lambda d: -np.maximum(0, np.maximum(d.d_N - 2.6, 1.9 - d.d_N)), True),
        "C2": (lambda d: d.cos_az, True),
        "T1": (lambda d: -np.maximum(0, np.maximum(3.0 - d.d_min, d.d_min - 6.0)), False)}
def per_pair(g, f):
    y = g.lddt_pli.values; x = f.values
    ok = ~np.isnan(x); y, x = y[ok], x[ok]
    if len(y) < 4: return None
    gain = float(y[x == x.max()].mean() - y.mean())
    rho = float(spearmanr(x, y)[0]) if np.ptp(x) > 0 else np.nan
    return gain, rho, float(y.mean()), len(y)
def boot(vals, tg, nb=20000):
    t = np.array(sorted(set(tg))); idx = {u: np.where(tg == u)[0] for u in t}; vals = np.asarray(vals, float); out = np.empty(nb)
    for b in range(nb):
        pick = rng.choice(t, len(t)); sel = np.concatenate([idx[u] for u in pick]); v = vals[sel]; out[b] = np.nanmean(v) if np.isfinite(v).any() else np.nan
    return np.nanpercentile(out, [2.5, 97.5])
def null_gain(groups, nd=200000):
    ys = [g.lddt_pli.values for g in groups]; n = np.array([len(y) for y in ys]); mu = np.array([y.mean() for y in ys]); L = n.max()
    pad = np.full((len(ys), L), np.nan); 
    for i, y in enumerate(ys): pad[i, :len(y)] = y
    G = np.empty(nd); B = 20000
    for s in range(0, nd, B):
        m = min(B, nd - s); u = (rng.random((m, len(ys))) * n).astype(int); G[s:s+m] = (pad[np.arange(len(ys)), u] - mu).mean(axis=1)
    return G
def run(label, d, rule):
    fn, _ = FEAT[rule]; res = []; 
    for pair, g in d.groupby("pair"):
        r = per_pair(g, fn(g))
        if r: res.append((pair, g.uniprot.iloc[0], *r))
    R = pd.DataFrame(res, columns=["pair", "uniprot", "gain", "rho", "mean_lddt", "n"]); tg = R.uniprot.values
    groups = [g for p, g in d.groupby("pair") if p in set(R.pair)]
    G = null_gain(groups); gain = R.gain.mean(); lo, hi = boot(R.gain.values, tg); rlo, rhi = boot(R.rho.values, tg)
    out = {"set": label, "rule": rule, "pairs": int(len(R)), "targets": int(R.uniprot.nunique()), "informative_pairs": int(R.rho.notna().sum()),
           "mean_rho": round(float(np.nanmean(R.rho)), 4), "rho_ci": [round(float(rlo), 4), round(float(rhi), 4)], "frac_rho_pos": round(float((R.rho > 0).sum() / max(1, R.rho.notna().sum())), 3),
           "gain": round(float(gain), 4), "gain_ci": [round(float(lo), 4), round(float(hi), 4)], "null_p95": round(float(np.percentile(G, 95)), 4), "null_sd": round(float(G.std()), 4),
           "p_vs_null": round(float((G >= gain).mean()), 5), "mean_headroom_gap": round(float(d.groupby('pair').gap.first().mean()), 3)}
    out["K2_pass"] = bool(out["mean_rho"] > 0 and out["rho_ci"][0] > 0 and gain > out["null_p95"]); return out, R
results = []
strata = {"PC": D[D.pred_typeII], "C2": D[D.pred_typeII], "T1": D[~D.pred_typeII]}
for label, sel in (("matched_headroom", lambda d: d[d.gap >= 0.10]), ("all_extracted", lambda d: d)):
    for rule, d in strata.items():
        dd = sel(d)
        if dd.pair.nunique() >= 5: o, _ = run(label, dd, rule); results.append(o)
df = pd.DataFrame(results); df.to_csv("data/processed/rules_p450/k2_results.csv", index=False); json.dump(results, open("data/processed/rules_p450/k2_results.json", "w"), indent=1)
pd.set_option("display.width", 250); print(df[["set", "rule", "pairs", "targets", "informative_pairs", "mean_rho", "rho_ci", "frac_rho_pos", "gain", "gain_ci", "null_p95", "p_vs_null", "K2_pass"]].to_string(index=False))
pc = df[(df.rule == "PC") & (df.set == "matched_headroom")]
print("\nK0 (positive control PC on matched headroom): ", "OK, harness valid" if len(pc) and pc.iloc[0].mean_rho > 0 and pc.iloc[0].gain > 0 else "FAILED: harness invalid, no other conclusion may be drawn")
