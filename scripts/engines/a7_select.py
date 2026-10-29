"""A7 (PREREG_engine_bakeoff.md): shipped consensus selector (cypstruct.xengine) on the A6 repaired pools. CPU only.
python scripts/engines/a7_select.py          (run from the repo root; featurises 2 x 1,740 repaired poses, then writes data/processed/engines/bioemu2_a7_*)
References: data/processed/reference_set_cyp3a4.npz AS SHIPPED (fixed for every arm and seed). Leave-self-out only for a pose within 0.05 A max-abs of a reference.
Gated score = LDDT-PLI if PB pass else 0. Dropped from pools: poses with no usable after-score (cannot be selected)."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src"))
from cypstruct import xengine as X, pose as P
OUTD = ROOT / "data/processed/engines"
LIGS = sorted(pd.read_csv(ROOT / "data/processed/validation_ligands.csv").id)
rel = pd.read_csv(ROOT / "data/processed/validation_release_dates.csv").set_index("id")
UN = np.array([pd.to_datetime(rel.loc[l, "release"]) > pd.Timestamp("2023-06-01") for l in LIGS])
refs = X.load_reference(ROOT / "data/processed/reference_set_cyp3a4.npz")


def ci(x, n=20000):
    x = np.asarray(x, float); s = np.random.default_rng(1).choice(x, (n, len(x))).mean(1); return [round(float(v), 4) for v in np.percentile(s, [2.5, 97.5])]


def cif_path(seed, lig, tag):
    for base in (f"D:/cyp_scratch/bioemu2_A5/R6_conv{seed}", f"D:/cyp_scratch/bioemu2_A5/R_conv{seed}"):
        p = Path(base) / lig / f"sample_{tag}.cif"
        if p.exists(): return p
    return None


def xeng_of(v, lig):
    rl = refs[lig]; same = [i for i, r in enumerate(rl) if len(r) == len(v) and float(np.abs(r - v).max()) < 0.05]
    use = [r for i, r in enumerate(rl) if i not in same]
    return X.xeng_score(v, use), len(same)


def featurise(seed):
    f = OUTD / f"bioemu2_a7_xeng_seed{seed}.csv"
    if f.exists(): return pd.read_csv(f)
    d = pd.read_csv(OUTD / f"bioemu2_a6_seed{seed}_per_pose.csv"); d = d[d.l1.notna()]
    rows = []
    for r in d.itertuples():
        p = cif_path(seed, r.ligand, r.tag)
        if p is None: rows.append((r.ligand, r.tag, np.nan, -1)); continue
        try:
            v = X.in_heme_frame(P.load_structure(p)); x, ns = xeng_of(v, r.ligand) if v is not None else (np.nan, -1)
        except Exception:
            x, ns = np.nan, -1
        rows.append((r.ligand, r.tag, x, ns))
    o = pd.DataFrame(rows, columns=["ligand", "tag", "xeng", "n_selfref"]); o.to_csv(f, index=False); return o


def sel_stats(df, score_col):
    """df: ligand, xeng, score. Returns per-ligand selected / oracle / random (aligned to LIGS)."""
    s = X.select(df[["ligand", "xeng", score_col]].reset_index(drop=True)).set_index("ligand")[score_col]
    g = df.groupby("ligand")[score_col]
    out = pd.DataFrame({"sel": s, "orc": g.max(), "rnd": g.mean()}).reindex(LIGS)
    rho = df.groupby("ligand").apply(lambda t: t.xeng.corr(t[score_col], method="spearman") if len(t) > 2 else np.nan)
    out["rho"] = rho.reindex(LIGS); return out


def summ(x, mask=None):
    x = np.asarray(x, float); x = x if mask is None else x[mask]; return {"mean": round(float(np.nanmean(x)), 4), "ci": ci(x[~np.isnan(x)]), "n": int((~np.isnan(x)).sum())}


# ---------------- incumbent: shipped selector on the unrepaired Boltz pool ----------------
xv = pd.read_csv(ROOT / "data/processed/xeng_val87b.csv"); xv["sample"] = xv["sample"].astype(str).str.replace("input_model_", "").astype(int)
b = pd.read_csv(ROOT / "data/processed/poses_scored_val87b.csv"); b = b[b.arm == "unsteered"].copy(); b["sample"] = b["sample"].astype(str).str.replace("input_model_", "").astype(int)
pb = pd.read_csv(ROOT / "data/processed/engines/boltz_pb.csv"); pb["sample"] = pb.file.str.replace("input_model_", "").str.replace(".cif", "").astype(int)
inc = b.merge(pb[["ligand", "sample", "pb_status"]], on=["ligand", "sample"], how="left").merge(xv, on=["ligand", "sample"], how="left")
inc["ungated"] = inc.lddt_pli; inc["gated"] = np.where(inc.pb_status == "pass", inc.lddt_pli, 0.0)
assert inc.xeng.notna().all() and len(inc) == 1740, (inc.xeng.isna().sum(), len(inc))
I_un = sel_stats(inc, "ungated"); I_g = sel_stats(inc, "gated")
repro = {"selected": round(float(I_un.sel.mean()), 4), "oracle": round(float(I_un.orc.mean()), 4), "random": round(float(I_un.rnd.mean()), 4)}
print("incumbent ungated (must be 0.6164 / 0.6975 / 0.5784):", repro)
# A7 sanity gate as executed: selected and oracle must match 0.6164 / 0.6975 (random is 0.5769, the FINDING 011 / 052 figure; the 0.5784 written in the A7 gate text is a different FINDING 011/013 number, see the A7 RESULT deviations)
assert abs(repro["selected"] - 0.6164) < 5e-4 and abs(repro["oracle"] - 0.6975) < 5e-4 and abs(repro["random"] - 0.5769) < 5e-4, "REPRODUCTION FAILED"
# depth-matched unrepaired 10-draw (the 10 poses that were repaired, A6 draw)
rng = np.random.default_rng(7); keep = []
for l in LIGS:
    bl = inc[inc.ligand == l].sort_values("sample"); keep.append(bl.iloc[rng.choice(len(bl), 10, replace=False)])
inc10 = pd.concat(keep); I10_g = sel_stats(inc10, "gated")
res = {"incumbent": {"ungated_repro": repro, "gated": {k: summ(I_g[k]) for k in ("sel", "orc", "rnd")}, "ungated_sel_all87": summ(I_un.sel),
                     "gated_sel_minus_rnd": summ(I_g.sel - I_g.rnd), "depth_matched_10_gated": {k: summ(I10_g[k]) for k in ("sel", "orc", "rnd")}}}

for seed in (1, 2):
    xf = featurise(seed); d = pd.read_csv(OUTD / f"bioemu2_a6_seed{seed}_per_pose.csv").merge(xf, on=["ligand", "tag"], how="inner")
    d = d[d.l1.notna() & d.xeng.notna()].copy(); d["gated"] = d.g1
    pools = {"R-B": d[d.arm == "bz"], "R-P": d[d.arm == "px"], "R-U": d}
    S = {n: sel_stats(p, "gated") for n, p in pools.items()}
    o = {"n_poses": {n: int(len(p)) for n, p in pools.items()}, "n_dropped_vs_870": {"bz": 870 - int((d.arm == "bz").sum()), "px": 870 - int((d.arm == "px").sum())},
         "selfref_events": int((xf.n_selfref > 0).sum()), "pools": {}}
    for n, T in S.items():
        for sub, m in (("ALL87", np.ones(len(LIGS), bool)), ("UNSEEN", UN)):
            oo = {"selected": summ(T.sel, m), "oracle": summ(T.orc, m), "random": summ(T.rnd, m), "sel_minus_random": summ(T.sel - T.rnd, m), "spearman_xeng_vs_score_mean": round(float(np.nanmean(T.rho[m])), 3),
                  "delta_vs_incumbent_gated20": summ(T.sel - I_g.sel, m), "delta_vs_incumbent_ungated_0.6164": summ(T.sel - I_un.sel, m),
                  "delta_vs_depth_matched_unrepaired10": summ(T.sel - I10_g.sel, m)}
            o["pools"].setdefault(n, {})[sub] = oo
        a, u = o["pools"][n]["ALL87"]["delta_vs_incumbent_gated20"], o["pools"][n]["UNSEEN"]["delta_vs_incumbent_gated20"]
        o["pools"][n]["PASS_parts"] = {"delta_ge_0.010": a["mean"] >= 0.010, "ci_excl_0": a["ci"][0] > 0, "unseen_delta_positive": u["mean"] > 0, "within_pm_0.010": abs(a["mean"]) <= 0.010, "inside_noise_floor_0.0138": a["mean"] < 0.0138}
    o["union_minus_repairedBoltz"] = {sub: summ((S["R-U"].sel - S["R-B"].sel).values, m) for sub, m in (("ALL87", np.ones(len(LIGS), bool)), ("UNSEEN", UN))}
    res[f"seed{seed}"] = o
# verdict per pool under the frozen rule
ver = {}
for n in ("R-B", "R-P", "R-U"):
    ok = []
    for seed in (1, 2):
        pp = res[f"seed{seed}"]["pools"][n]["PASS_parts"]; ok.append(pp["delta_ge_0.010"] and pp["ci_excl_0"] and pp["unseen_delta_positive"])
    fail = [(res[f"seed{s}"]["pools"][n]["PASS_parts"]["within_pm_0.010"] or not res[f"seed{s}"]["pools"][n]["PASS_parts"]["ci_excl_0"]) for s in (1, 2)]
    ver[n] = "PASS" if all(ok) else ("FAIL" if any(fail) else "UNSTABLE")
res["verdict"] = ver
json.dump(res, open(OUTD / "bioemu2_a7_selection.json", "w"), indent=1); print(json.dumps(res, indent=1))
