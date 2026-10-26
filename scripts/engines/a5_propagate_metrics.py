"""A5 arm R metrics (PREREG_engine_bakeoff.md AMENDMENT A5), frozen PASS conditions (i)-(iii).
python scripts/engines/a5_propagate_metrics.py AFTER_SEED1.csv [AFTER_SEED2.csv]     (score_engine.py outputs; sample = sample_px_<k>.cif / sample_bz_<id>.cif)
Before: Protenix A2b scores (protenix_a2b_scores.csv, 280 poses); Boltz = the seed-7 10-draw of a3_metrics.py with PB from boltz_pb.csv.
Gated LDDT-PLI = LDDT-PLI if PoseBusters status == 'pass' else 0 (portal behaviour). Ligand-bootstrap CIs: 20,000 draws, seed 1, over the 28 pilot ligands.
A pose with no usable after-score (scoring error, failed prep) counts as a PB FAILURE with gated 0 in the pass-rate / gated metrics (conservative) and is excluded from raw LDDT changes."""
import sys, json, numpy as np, pandas as pd
files = [a for a in sys.argv[1:] if not a.startswith("--")]
rel = pd.read_csv("data/processed/validation_release_dates.csv").set_index("id"); idx = pd.read_csv("D:/cyp_scratch/bioemu2_A5/R_inputs/index.csv")
LIGS = sorted(json.load(open("data/processed/engine_bakeoff_pilot_set.json"))["pilot_ligands"])
unseen = {l: pd.to_datetime(rel.loc[l, "release"]) > pd.Timestamp("2023-06-01") for l in LIGS}


def ci(x, n=20000):
    x = np.asarray(x, float); s = np.random.default_rng(1).choice(x, (n, len(x))).mean(1); return [round(float(v), 4) for v in np.percentile(s, [2.5, 97.5])]


# ---- before tables, keyed (ligand, tag) ----
px = pd.read_csv("data/processed/engines/protenix_a2b_scores.csv"); px["tag"] = "px_" + px["sample"].str.extract(r"sample_(\d+)")[0]
b = pd.read_csv("data/processed/poses_scored_val87b.csv"); b = b[b.arm == "unsteered"].copy(); b["sample"] = b["sample"].astype(str).str.replace("input_model_", "").astype(int)
pb = pd.read_csv("data/processed/engines/boltz_pb.csv"); pb["sample"] = pb.file.str.replace("input_model_", "").str.replace(".cif", "").astype(int)
b = b.merge(pb[["ligand", "sample", "pb_status"]], on=["ligand", "sample"], how="left"); b["tag"] = "bz_" + b["sample"].astype(str)
rng = np.random.default_rng(7); pick = []
for l in LIGS:
    bl = b[b.ligand == l].sort_values("sample"); pick.append(bl.iloc[rng.choice(len(bl), 10, replace=False)])
bz = pd.concat(pick); before = pd.concat([px[["ligand", "tag", "lddt_pli", "pb_status"]], bz[["ligand", "tag", "lddt_pli", "pb_status"]]])
full = pd.concat([px[["ligand", "tag"]], bz[["ligand", "tag"]]]); full["arm"] = full.tag.str[:2]  # the 560 intended starting poses
res = {}


def table(after, name):
    a = after.copy(); a["tag"] = a["sample"].str.extract(r"sample_((?:px|bz)_\d+)")[0]
    d = full.merge(before.rename(columns={"lddt_pli": "l0", "pb_status": "p0"}), on=["ligand", "tag"], how="left").merge(
        a[["ligand", "tag", "lddt_pli", "pb_status"]].rename(columns={"lddt_pli": "l1", "pb_status": "p1"}), on=["ligand", "tag"], how="left")
    d["p0pass"] = d.p0 == "pass"; d["p1pass"] = d.p1 == "pass"      # missing -> False
    d["g0"] = np.where(d.p0pass, d.l0, 0.0); d["g1"] = np.where(d.p1pass & d.l1.notna(), d.l1, 0.0)
    d.to_csv(f"data/processed/engines/bioemu2_propagate_{name}_per_pose.csv", index=False)
    out = {}
    for arm in ("px", "bz"):
        s = d[d.arm == arm]; n = len(s); o = {"n_poses": n, "n_scored_after": int(s.l1.notna().sum()), "pb_pass_before": float(s.p0pass.mean()), "pb_pass_after": float(s.p1pass.mean())}
        good = s[s.p0pass & s.l1.notna()]; o["n_pb_pass_before"] = int(s.p0pass.sum()); o["d_lddt_on_prior_pass_mean"] = float((good.l1 - good.l0).mean())
        pl = good.assign(dl=good.l1 - good.l0).groupby("ligand").dl.mean(); o["d_lddt_on_prior_pass_ligand_ci"] = ci(pl.values)
        both = s[s.l1.notna()]; o["raw_lddt_before_mean"] = float(both.l0.mean()); o["raw_lddt_after_mean"] = float(both.l1.mean())
        L = s.groupby("ligand").agg(g0=("g0", "mean"), g1=("g1", "mean"), p1=("p1pass", "mean"), p0=("p0pass", "mean")).reindex(LIGS)
        o["gated_before"] = float(L.g0.mean()); o["gated_after"] = float(L.g1.mean()); dd = L.g1 - L.g0
        o["gated_after_minus_before"] = float(dd.mean()); o["gated_after_minus_before_ci"] = ci(dd)
        o["unseen_gated_after_minus_before"] = float(dd[[unseen[l] for l in LIGS]].mean()); o["_L"] = L
        out[arm] = o
    # (iii) repaired Protenix gated mean vs UNREPAIRED Boltz gated mean
    g_b = out["bz"]["_L"].g0; d3 = out["px"]["_L"].g1 - g_b
    out["iii"] = {"px_after_gated": out["px"]["gated_after"], "boltz_gated": float(g_b.mean()), "diff": float(d3.mean()), "ci": ci(d3), "unseen_diff": float(d3[[unseen[l] for l in LIGS]].mean()), "n_unseen": int(sum(unseen.values()))}
    # reference: same comparison with UNREPAIRED Protenix, and repaired Boltz vs unrepaired Boltz
    d0 = out["px"]["_L"].g0 - g_b; out["iii"]["unrepaired_px_minus_boltz"] = float(d0.mean()); out["iii"]["unrepaired_ci"] = ci(d0)
    d4 = out["bz"]["_L"].g1 - g_b; out["iii"]["repaired_boltz_minus_boltz"] = float(d4.mean()); out["iii"]["repaired_boltz_ci"] = ci(d4)
    d5 = out["px"]["_L"].g1 - out["bz"]["_L"].g1; out["iii"]["repaired_px_minus_repaired_boltz"] = float(d5.mean()); out["iii"]["repaired_px_minus_repaired_boltz_ci"] = ci(d5)
    for arm in ("px", "bz"): out[arm].pop("_L")
    c1 = out["px"]["pb_pass_after"] >= 0.80; c2 = out["px"]["d_lddt_on_prior_pass_mean"] >= -0.03; c3 = out["iii"]["diff"] >= 0.03 and out["iii"]["ci"][0] > 0
    out["PASS"] = {"i_pb_ge_80": bool(c1), "ii_no_move_ge_-0.03": bool(c2), "iii_gated_ge_+0.03_ci_excl_0": bool(c3), "ALL": bool(c1 and c2 and c3)}
    res[name] = out; print(f"=== {name} ==="); print(json.dumps(out, indent=1)); return d


ds = {}
for i, f in enumerate(files, 1): ds[i] = table(pd.read_csv(f), f"seed{i}")
if len(ds) == 2:  # seed agreement (is a 'gain' just resampling noise?)
    m = ds[1].merge(ds[2], on=["ligand", "tag"], suffixes=("_1", "_2")); ok = m.l1_1.notna() & m.l1_2.notna()
    for arm in ("px", "bz"):
        s = m[ok & (m.arm_1 == arm)]
        print(f"[seed1 vs seed2 {arm}] n={len(s)} mean|dLDDT|={np.abs(s.l1_1 - s.l1_2).mean():.4f} corr={np.corrcoef(s.l1_1, s.l1_2)[0, 1]:.3f} "
              f"PB pass seed1 {m[m.arm_1 == arm].p1pass_1.mean():.3f} seed2 {m[m.arm_1 == arm].p1pass_2.mean():.3f}")
json.dump(res, open("data/processed/engines/bioemu2_propagate_metrics.json", "w"), indent=1)
