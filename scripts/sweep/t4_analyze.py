"""T4 stage 3: minimum-Bayes-risk selection vs the shipped cross-engine medoid on val87b unsteered.
Frozen gate (docs/PREREG_inductive_bias_sweep.md): PASS iff MBR - incumbent >= +0.010 with ligand-bootstrap
CI (20,000 draws, seed 1) excluding 0 AND gain not confined to Type II alone. FAIL = within +/-0.010 or worse.
Everything under 'POST-HOC' is labelled and cannot change the verdict.
"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
from scipy.stats import spearmanr
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src"))
OUT = ROOT / "data/processed/sweep"
ps = pd.read_csv(ROOT / "data/processed/poses_scored_val87b.csv"); ps = ps[ps.arm == "unsteered"][["ligand", "sample", "lddt_pli", "cls"]]
xe = pd.read_csv(ROOT / "data/processed/xeng_val87b.csv")
pw = pd.read_csv(OUT / "t4_pairwise_lddt.csv")
U = pw.groupby(["ligand", "sample"]).lddt_vs_ref.mean().rename("mbr").reset_index()
nref = pw.groupby("ligand").ref.nunique().rename("n_ref")
pb = pd.read_csv(ROOT / "data/processed/engines/boltz_pb.csv"); pb["sample"] = pb.file.str.replace(".cif", "", regex=False)
pb["pass"] = (pb.pb_status == "pass")
d = ps.merge(xe, on=["ligand", "sample"]).merge(U, on=["ligand", "sample"]).merge(pb[["ligand", "sample", "pass"]], on=["ligand", "sample"])
assert len(d) == 1740 and d.ligand.nunique() == 87 and d.isna().sum().sum() == 0
d = d.merge(nref, on="ligand")
ligs = sorted(d.ligand.unique())

def pick(df, col, sign, mask=None):
    """index of best pose per ligand by sign*col; restricted to mask if given."""
    x = df if mask is None else df[mask]
    return x.loc[(sign * x[col]).groupby(x.ligand).idxmax()]

inc = pick(d, "xeng", -1).set_index("ligand")
mbr = pick(d, "mbr", +1).set_index("ligand")
g = d.groupby("ligand")
L = pd.DataFrame(index=ligs)
L["cls"] = g.cls.first(); L["n_ref"] = g.n_ref.first()
L["random"] = g.lddt_pli.mean(); L["oracle"] = g.lddt_pli.max()
L["inc"] = inc.lddt_pli; L["mbr"] = mbr.lddt_pli
L["same_pick"] = (inc["sample"] == mbr["sample"])
# PB-gated
d["gl"] = d.lddt_pli * d["pass"]
L["random_g"] = d.groupby("ligand").gl.mean()
inc = pick(d, "xeng", -1).set_index("ligand"); mbr = pick(d, "mbr", +1).set_index("ligand")
L["inc_g"] = inc.gl; L["mbr_g"] = mbr.gl
# best passing by criterion (0 if no pose passes)
npass = d.groupby("ligand")["pass"].sum(); L["n_pass"] = npass
dp = d[d["pass"]]
incp = dp.loc[(-dp.xeng).groupby(dp.ligand).idxmax()].set_index("ligand"); mbrp = dp.loc[dp.mbr.groupby(dp.ligand).idxmax()].set_index("ligand")
L["inc_bp"] = incp.lddt_pli.reindex(L.index).fillna(0.0); L["mbr_bp"] = mbrp.lddt_pli.reindex(L.index).fillna(0.0)
L["random_p"] = dp.groupby("ligand").lddt_pli.mean().reindex(L.index).fillna(0.0)   # random among passing poses
L.to_csv(OUT / "t4_per_ligand.csv", index_label="ligand")

rng = np.random.default_rng(1); B = 20000; n = len(L)
idx = rng.integers(0, n, size=(B, n))
def boot(v):
    v = np.asarray(v, float); m = v[idx].mean(1)
    return dict(mean=float(v.mean()), lo=float(np.percentile(m, 2.5)), hi=float(np.percentile(m, 97.5)), p_le0=float((m <= 0).mean()))
res = {"n": n, "mean_n_ref": float(L.n_ref.mean()), "bootstrap": "20000 ligand resamples, seed 1, percentile 95% CI"}
res["means"] = {c: float(L[c].mean()) for c in ["random", "inc", "mbr", "oracle", "random_g", "inc_g", "mbr_g", "random_p", "inc_bp", "mbr_bp"]}
res["same_pick_frac"] = float(L.same_pick.mean())
def block(sub, rows):
    s = L.loc[sub]; out = {"n": int(len(s))}
    for name, (a, b) in rows.items():
        out[name] = (float((s[a] - s[b]).mean()))
    return out
# the primary comparisons (full 87), bootstrapped
res["primary"] = {
  "mbr_minus_random": boot(L.mbr - L.random), "inc_minus_random": boot(L.inc - L.random),
  "mbr_minus_inc": boot(L.mbr - L.inc)}
d_primary = res["primary"]["mbr_minus_inc"]
# class strata (each bootstrapped within-class, same seed stream per class)
res["by_class"] = {}
for c, s in L.groupby("cls"):
    r2 = np.random.default_rng(1); ii = r2.integers(0, len(s), size=(B, len(s)))
    def bc(v):
        v = np.asarray(v, float); m = v[ii].mean(1); return dict(mean=float(v.mean()), lo=float(np.percentile(m, 2.5)), hi=float(np.percentile(m, 97.5)))
    res["by_class"][c] = {"n": int(len(s)), "random": float(s.random.mean()), "inc": float(s.inc.mean()), "mbr": float(s.mbr.mean()), "oracle": float(s.oracle.mean()),
        "inc_minus_random": bc(s.inc - s.random), "mbr_minus_random": bc(s.mbr - s.random), "mbr_minus_inc": bc(s.mbr - s.inc), "same_pick_frac": float(s.same_pick.mean())}
# PB-gated
def gate(a, b, r):
    return {"mbr_minus_inc": boot(L[a] - L[b]), "mbr_minus_random": boot(L[a] - L[r]), "inc_minus_random": boot(L[b] - L[r])}
res["pb_gated_score_selected_pose_or_0"] = gate("mbr_g", "inc_g", "random_g")
res["pb_best_passing_by_criterion"] = {**gate("mbr_bp", "inc_bp", "random_p"), "ligands_with_no_passing_pose": int((L.n_pass == 0).sum()), "pb_pass_rate": float(d["pass"].mean())}
# verdict (frozen)
gain_inc = d_primary["mean"]; ci_ex0 = d_primary["lo"] > 0
typeI_pos = res["by_class"]["type_I_active_site"]["mbr_minus_inc"]["mean"] > 0
typeII_pos = res["by_class"]["type_II_coordinated"]["mbr_minus_inc"]["mean"] > 0
primary_pass = gain_inc >= 0.010 and ci_ex0
not_confined = typeI_pos and typeII_pos
if primary_pass and not_confined: v = "PASS"
elif gain_inc >= 0.010: v = "NOT PASS (point gain clears +0.010 but the CI includes 0; the prereg defines no band between PASS and FAIL, so PASS is not achieved)"
else: v = "FAIL"
res["verdict"] = {"gain_over_incumbent": gain_inc, "ci_excludes_0": bool(ci_ex0), "gain_ge_0.010": bool(gain_inc >= 0.010), "typeI_gain_positive": bool(typeI_pos), "typeII_gain_positive": bool(typeII_pos), "verdict": v}

# ---------------- POST-HOC (cannot change verdict) ----------------
ph = {}
rho = []
for l, s in d.groupby("ligand"):
    if s.mbr.nunique() > 1 and s.lddt_pli.nunique() > 1: rho.append((spearmanr(s.mbr, s.lddt_pli)[0], spearmanr(-s.xeng, s.lddt_pli)[0], spearmanr(s.mbr, -s.xeng)[0]))
rho = np.array(rho)
ph["within_ligand_rho_mbr_vs_truth_mean"] = float(rho[:, 0].mean()); ph["within_ligand_rho_negxeng_vs_truth_mean"] = float(rho[:, 1].mean())
ph["within_ligand_rho_mbr_vs_negxeng_mean"] = float(rho[:, 2].mean())
ph["frac_ligands_mbr_rho_positive"] = float((rho[:, 0] > 0).mean()); ph["frac_ligands_xeng_rho_positive"] = float((rho[:, 1] > 0).mean())
# random-feature null for MBR-vs-random (same harness): 4000 draws
rr = np.random.default_rng(7); gl = {l: s.lddt_pli.values for l, s in d.groupby("ligand")}
null = np.array([np.mean([v[rr.integers(len(v))] - v.mean() for v in gl.values()]) for _ in range(4000)])
ph["null_random_selector_gain"] = dict(p95=float(np.percentile(null, 95)), p99=float(np.percentile(null, 99)))
ph["mbr_gain_over_random_p_vs_null"] = float((null >= res["primary"]["mbr_minus_random"]["mean"]).mean())
# paired agreement: when picks differ, who wins
dif = L[~L.same_pick]; ph["n_ligands_picks_differ"] = int(len(dif)); ph["when_differ_mbr_minus_inc_mean"] = float((dif.mbr - dif.inc).mean()); ph["when_differ_mbr_wins"] = int(((dif.mbr - dif.inc) > 0).sum()); ph["when_differ_inc_wins"] = int(((dif.mbr - dif.inc) < 0).sum())
# pseudo-truth quality: how well does reference consensus predict truth? corr of pose-level mean-over-refs vs truth
ph["pooled_within_ligand_demeaned_corr_mbr_truth"] = float(np.corrcoef(d.mbr - d.groupby("ligand").mbr.transform("mean"), d.lddt_pli - d.groupby("ligand").lddt_pli.transform("mean"))[0, 1])
res["POST_HOC"] = ph
json.dump(res, open(OUT / "t4_results.json", "w"), indent=1)
print(json.dumps(res, indent=1))
