"""F4 (which scoring factor was absent - POST-HOC UPPER BOUND, LEAKY: uses the truth) and F5 (weight needed to flip the pick, and whether the same weight helps on the
87 validation ligands). Outputs data/processed/postmortem/f4_terms.csv, f5_weights.csv.  python -P scripts/postmortem/pm_f45.py"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from pm_core import *
import pandas as pd
from scipy.stats import spearmanr
import pm_terms as T

TERMS = ["elec", "hbond", "hydrophobic", "desolv", "strain", "steric", "iron"]
LIVE = ["OCNT-2312554","OCNT-2313038","OCNT-2313300","OCNT-2313397","OCNT-2313429","OCNT-2395328","OCNT-2395415","OCNT-2395457","OCNT-2395503","OCNT-2395712"]
rng = np.random.default_rng(56)

pose = pd.read_csv("D:/cyp_scratch/pm/pose_table.csv"); pose = pose[pose.engine == "boltz2"]
tt = pd.read_csv("D:/cyp_scratch/pm/terms_test.csv").rename(columns={"ligand": "id"})
d = pose.merge(tt[["id", "pose"] + TERMS], on=["id", "pose"])
d["pb_pass"] = d.pb_status == "pass"
sel = pd.read_csv("D:/cyp_scratch/pm/select_per_ligand.csv").set_index("id")

def zwithin(df, col):
    g = df.groupby("id")[col]; v = df[col].fillna(g.transform("mean"))
    s = v.groupby(df["id"]).transform("std").replace(0, 1).fillna(1)
    return ((v - v.groupby(df["id"]).transform("mean")) / s).fillna(0.0)

for t in TERMS: d["z_" + t] = zwithin(d, t)
d["z_xeng"] = zwithin(d, "xeng"); d["z_all7"] = d[["z_" + t for t in TERMS]].mean(axis=1)

# truth-pose value of each term (truth ligand in the truth protein)
geom = pd.read_csv("D:/cyp_scratch/pm/geom_per_ligand.csv").set_index("id")
truth_vals = {}
for oc in IDS:
    pc = [c for c in load_truth(oc) if c.name == geom.loc[oc, "primary_copy"]][0]
    truth_vals[oc] = T.features(pc.cx, T.SMI_TEST[oc])
tv = pd.DataFrame(truth_vals).T

rows = []
for subset, ids in (("all20", IDS), ("live10", LIVE)):
    ds = d[d.id.isin(ids)]
    for rd in ("repo", "mdl"):
        base_rand = ds[ds.pb_pass].groupby("id")[rd].mean().mean()
        shipped = sel.loc[ids, f"shipped_{rd}"].mean()
        for term in TERMS + ["all7"]:
            rhos, picks, prefer, pct = [], [], [], []
            for oc, g in ds.groupby("id"):
                rhos.append(spearmanr(g["z_" + term], g[rd])[0])
                gp = g[g.pb_pass]; pk = gp.loc[gp["z_" + term].idxmax()]; picks.append(pk[rd])
                oracle = gp.loc[gp[rd].idxmax()]; sh = g[g.pose == sel.loc[oc, "shipped"]].iloc[0]
                prefer.append(float(oracle["z_" + term] > sh["z_" + term]))
                if term != "all7":
                    pct.append(float((g[term].fillna(g[term].mean()) < tv.loc[oc, term]).mean() + 0.5 * (g[term].fillna(g[term].mean()) == tv.loc[oc, term]).mean()))
            rows.append(dict(subset=subset, reading=rd, term=term, mean_within_rho=np.nanmean(rhos), frac_rho_pos=np.mean(np.array(rhos) > 0),
                             pick_by_term_alone=np.mean(picks), gain_vs_random_pbpass=np.mean(picks) - base_rand, shipped_minus_random=shipped - base_rand,
                             frac_term_prefers_oracle_over_shipped=np.mean(prefer),
                             truth_pose_percentile_in_pool=np.mean(pct) if pct else np.nan))
f4 = pd.DataFrame(rows); f4.round(4).to_csv(ROOT / "data/processed/postmortem/f4_terms.csv", index=False)

# ---- F5: weight sweep on test; minimal flip weight; same weight on the 87 validation ligands ----
tv_ = pd.read_csv("D:/cyp_scratch/pm/terms_val.csv").rename(columns={"ligand": "id", "pose": "sample"})
vx = pd.read_csv(ROOT / "data/processed/xeng_val87b.csv").rename(columns={"ligand": "id"})
vs = pd.read_csv(ROOT / "data/processed/poses_scored_val87b.csv"); vs = vs[vs.arm == "unsteered"][["ligand", "sample", "lddt_pli"]].rename(columns={"ligand": "id"})
V = vx.merge(vs, on=["id", "sample"]).merge(tv_[["id", "sample"] + TERMS], on=["id", "sample"])
for t in TERMS: V["z_" + t] = zwithin(V, t)
V["z_xeng"] = zwithin(V, "xeng"); V["z_all7"] = V[["z_" + t for t in TERMS]].mean(axis=1)
def pick_mean(df, col, w, term):
    sc = -df.z_xeng + w * df["z_" + term]; idx = sc.groupby(df.id).idxmax(); return df.loc[idx, col].values, df.loc[idx, "id"].values
def boot(delta, n=4000):
    b = [rng.choice(delta, len(delta)).mean() for _ in range(n)]; return np.percentile(b, [2.5, 97.5])
W = [0, 0.25, 0.5, 1, 2, 4]; rows = []
for rd in ("repo", "mdl"):
    for term in TERMS + ["all7"]:
        res = {}
        for w in W:
            sc = []
            for oc, g in d.groupby("id"):
                gp = g[g.pb_pass]; s = -gp.z_xeng + w * gp["z_" + term]; sc.append(gp.loc[s.idxmax(), rd])
            res[w] = np.array(sc)
        # minimal flip weight to ANY pose that beats the shipped pose (per ligand)
        flips = []
        for oc, g in d.groupby("id"):
            gp = g[g.pb_pass]; ship = sel.loc[oc, f"shipped_{rd}"]; best = None
            for w in np.linspace(0, 8, 161):
                s = -gp.z_xeng + w * gp["z_" + term]; pk = gp.loc[s.idxmax()]
                if pk.pose != sel.loc[oc, "shipped"]:
                    best = (w, pk[rd] - ship); break
            flips.append(best)
        fl_ok = [f for f in flips if f is not None]
        wstar = max(W, key=lambda w: res[w].mean())
        vb = V.groupby("id").apply(lambda g: g.loc[(-g.z_xeng).idxmax(), "lddt_pli"], include_groups=False)
        dv = {}
        for w in W[1:]:
            pv, ids_ = pick_mean(V, "lddt_pli", w, term); dv[w] = pv - vb.loc[ids_].values
        rows.append(dict(reading=rd, term=term, test_mean_by_w=";".join(f"{w}:{res[w].mean():.4f}" for w in W), best_w_on_test=wstar,
                         test_gain_at_best_w_vs_w0=res[wstar].mean() - res[0].mean(),
                         frac_ligands_flippable_below_w8=len(fl_ok) / len(flips), median_flip_w=np.median([f[0] for f in fl_ok]) if fl_ok else np.nan,
                         frac_flips_that_improve=np.mean([f[1] > 0 for f in fl_ok]) if fl_ok else np.nan,
                         val87_delta_at_best_w=(dv[wstar].mean() if wstar > 0 else 0.0),
                         val87_ci_lo=(boot(dv[wstar])[0] if wstar > 0 else 0.0), val87_ci_hi=(boot(dv[wstar])[1] if wstar > 0 else 0.0),
                         val87_delta_w1=dv[1].mean(), val87_delta_w1_ci=str(np.round(boot(dv[1]), 4).tolist())))
pd.DataFrame(rows).round(4).to_csv(ROOT / "data/processed/postmortem/f5_weights.csv", index=False)
print(f4[(f4.reading == "repo")].round(3).to_string()); print(pd.DataFrame(rows)[["reading", "term", "best_w_on_test", "test_gain_at_best_w_vs_w0", "median_flip_w", "frac_flips_that_improve", "val87_delta_at_best_w", "val87_ci_lo", "val87_ci_hi", "val87_delta_w1", "val87_delta_w1_ci"]].round(4).to_string())
tv.to_csv("D:/cyp_scratch/pm/truth_term_values.csv")
