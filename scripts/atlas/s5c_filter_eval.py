"""W9 step 5c: evaluate the elimination filter (Amendment 3 section B). python -P scripts/atlas/s5c_filter_eval.py"""
import sys, json
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from common import *
rng = np.random.default_rng(0)
M = pd.read_csv(SC / "filter_metrics.csv")
PT = pd.read_csv("D:/cyp_scratch/pm/pose_table.csv"); PT = PT[PT.engine == "boltz2"][["id", "pose", "xeng"]]
M = M.merge(PT, on=["id", "pose"], how="left")
pbf = SC / "pb_results.csv"; PB = pd.read_csv(pbf) if pbf.exists() else pd.DataFrame(columns=["kind", "id", "pose", "status"])
PB = PB[~PB.status.astype(str).str.startswith("error")].rename(columns={"status": "pb_new"})
M = M.merge(PB[["kind", "id", "pose", "pb_new"]], on=["kind", "id", "pose"], how="left")
M["pb"] = np.where(M.challenge == "CYP3A4", np.where(M.kind == "pool", M.pb_status, M.pb_new), M.pb_new)
M["pb_pass"] = np.where(pd.isna(M.pb), np.nan, (M.pb == "pass").astype(float))
M["pb_have"] = (~pd.isna(M.pb)).astype(int)

def bounds(truth):
    return dict(buried_lo=truth.buried_frac.min(), dens_lo=truth.density.min(), dens_hi=truth.density.max(), cont_lo=truth.n_contact.min(), cont_hi=truth.n_contact.max())

def violations(d, b):
    v = pd.DataFrame(index=d.index)
    v["C1"] = d.min_d < 2.2
    v["C2"] = d.buried_frac < b["buried_lo"]
    v["C3"] = (d.density < b["dens_lo"]) | (d.density > b["dens_hi"])
    v["C4"] = (d.n_contact < b["cont_lo"]) | (d.n_contact > b["cont_hi"])
    v["C5"] = d.pb_pass == 0.0
    if d.challenge.iloc[0] == "CYP3A4" and "fe_d" in d:
        near = d.fe_d <= 3.2
        donor = d.fe_el.isin(["N", "O", "S"])
        ang = d.sg_fe_x_angle >= 150
        v["C6a"] = near & ~(donor & (d.fe_d >= 1.8) & (d.fe_d <= 2.6) & ang)
        v["C6b"] = near & ~(donor & (d.fe_d >= 1.8) & (d.fe_d <= 3.1) & ang)
    return v

truth = {c: M[(M.challenge == c) & (M.kind == "truth")].copy() for c in ("CYP3A4", "PXR")}
pool = {c: M[(M.challenge == c) & (M.kind == "pool")].copy() for c in ("CYP3A4", "PXR")}
pool["CYP3A4"]["score"] = pool["CYP3A4"].score_repo; pool["CYP3A4"]["score_raw"] = pool["CYP3A4"].score_repo; pool["PXR"]["score"] = pool["PXR"].score_repo
# portal convention: a pose failing PoseBusters scores 0 (CYP3A4 pool has PB on disk; PXR pool PB was not run)
pool["CYP3A4"]["score_portal"] = np.where(pool["CYP3A4"].pb_pass == 0.0, 0.0, pool["CYP3A4"].score_repo)
rows = []; ftab = []
settings = [("PXR", "CYP3A4", "cross: derive PXR, test CYP3A4"), ("CYP3A4", "PXR", "cross: derive CYP3A4, test PXR"),
            ("CYP3A4", "CYP3A4", "own-challenge (bounds from all its truths; NOT held out)"), ("PXR", "PXR", "own-challenge (bounds from all its truths; NOT held out)")]
for der, tst, lab in settings:
    b = bounds(truth[der]); tv = violations(truth[tst], b); pv = violations(pool[tst], b)
    sc = pool[tst].score_portal if tst == "CYP3A4" else pool[tst].score
    wrong = sc < 0.5; wrong3 = sc < 0.3
    for rule in tv.columns:
        if rule == "C5" and der != tst: pass
        rej_t = tv[rule]; rej_p = pv[rule]
        if rule == "C5":
            have_t = truth[tst].pb_have == 1; have_p = pool[tst].pb_have == 1
            frr = rej_t[have_t].mean() if have_t.any() else np.nan; n_t = int(have_t.sum())
            sub = have_p
        else:
            frr = rej_t.mean(); n_t = len(rej_t); sub = pd.Series(True, index=pool[tst].index)
        rp = rej_p[sub]
        rows.append(dict(setting=lab, derive=der, test=tst, rule=rule, n_truth=n_t, truth_rejected=int(rej_t.sum()) if rule != "C5" else int(rej_t[truth[tst].pb_have == 1].sum()),
                         FRR=round(float(frr), 4) if frr == frr else np.nan, pass_1pct=bool(frr <= 0.01) if frr == frr else None,
                         n_pool=int(sub.sum()), pool_rejected=int(rp.sum()), wrong_rej_share=round(float(rp[wrong[sub]].mean()), 4) if wrong[sub].any() else np.nan,
                         right_rej_share=round(float(rp[~wrong[sub]].mean()), 4), precision=round(float(wrong[sub][rp].mean()), 4) if rp.any() else np.nan,
                         wrong3_rej_share=round(float(rp[wrong3[sub]].mean()), 4) if wrong3[sub].any() else np.nan, wrong_base_rate=round(float(wrong[sub].mean()), 4)))
R = pd.DataFrame(rows); R.to_csv(OUT / "filter_rules.csv", index=False); print(R.to_string())

# ---- leave-one-out FRR (own challenge, bounds from the other truths)
loo = []
for c in ("CYP3A4", "PXR"):
    t = truth[c].reset_index(drop=True); acc = {k: 0 for k in ("C2", "C3", "C4", "any234")}
    for i in range(len(t)):
        b = bounds(t.drop(i)); v = violations(t.iloc[[i]], b)
        for k in ("C2", "C3", "C4"): acc[k] += int(v[k].iloc[0])
        acc["any234"] += int(v[["C2", "C3", "C4"]].any(axis=1).iloc[0])
    loo.append(dict(challenge=c, n=len(t), **{f"loo_FRR_{k}": round(v / len(t), 4) for k, v in acc.items()}))
pd.DataFrame(loo).to_csv(OUT / "filter_loo_frr.csv", index=False); print(pd.DataFrame(loo))

# ---- pre-filter test.  Rules that pass 1% on the HELD-OUT truths (cross settings) are combined; PB-only and C1-only reported alongside
def evaluate(d, keepmask, selcol, ascending=True):
    o_all, o_f, s_all, s_f, zero = [], [], [], [], 0
    for lid, g in d.groupby("id"):
        k = keepmask[g.index]; gf = g[k]
        if len(gf) == 0: gf = g; zero += 1
        o_all.append(g.score.max()); o_f.append(gf.score.max())
        s_all.append(g.loc[g[selcol].idxmin() if ascending else g[selcol].idxmax()].score)
        sel = gf[selcol].idxmin() if ascending else gf[selcol].idxmax(); s_f.append(gf.loc[sel].score)
    return dict(oracle_all=np.mean(o_all), oracle_filtered=np.mean(o_f), sel_all=np.mean(s_all), sel_filtered=np.mean(s_f), zero_survivor_ligands=zero, n_ligands=len(o_all))

pf = []
for tst, der, selcol in (("CYP3A4", "PXR", "xeng"), ("PXR", "CYP3A4", "rmsd_to_medoid")):
    d = pool[tst].reset_index(drop=True); d["score"] = d.score_portal if tst == "CYP3A4" else d.score; b = bounds(truth[der]); v = violations(d, b)
    tvv = violations(truth[tst], b); ok = [r for r in v.columns if r != "C5" and tvv[r].mean() <= 0.01]
    configs = {"safe_cross_rules(" + "+".join(ok) + ")": (v[ok].any(axis=1) if ok else pd.Series(False, index=d.index)),
               "C1_only": v["C1"], "PB_only(where available)": (d.pb_pass == 0.0)}
    if tst == "CYP3A4": configs["all_rules_incl_C6a"] = v.any(axis=1)
    for name, rej in configs.items():
        keep = ~rej.fillna(False); r = evaluate(d.assign(), keep, selcol)
        # null: random deletion of the same number of poses per ligand
        nulls = []
        for _ in range(500):
            kp = pd.Series(True, index=d.index)
            for lid, g in d.groupby("id"):
                nrej = int(rej[g.index].sum())
                if nrej: kp[rng.choice(g.index, nrej, replace=False)] = False
            nulls.append(evaluate(d, kp, selcol)["sel_filtered"])
        r.update(pool=tst, config=name, n_rejected=int(rej.sum()), n_pool=len(d), null_sel_mean=float(np.mean(nulls)), null_sel_p95=float(np.percentile(nulls, 95)), null_sel_p5=float(np.percentile(nulls, 5)))
        pf.append(r)
P = pd.DataFrame(pf).round(4); P.to_csv(OUT / "filter_prefilter.csv", index=False); print(P.to_string())
# truth-level metric summary for the finding
S = M[M.kind == "truth"].groupby("challenge")[["min_d", "buried_frac", "n_contact", "density"]].describe().T; S.round(3).to_csv(OUT / "truth_constraint_ranges.csv"); print(S.round(3).to_string())
print(M[M.kind == "pool"].groupby("challenge")[["min_d", "buried_frac", "n_contact", "density"]].describe().T.round(3).to_string())
print("pb coverage", M.groupby(["challenge", "kind"]).pb_have.mean().to_dict())
