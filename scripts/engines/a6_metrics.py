"""A6 metrics (PREREG_engine_bakeoff.md AMENDMENT A6): arm R on all 87 validation ligands, PASS conditions (i)-(iii), the decisive repaired-Protenix vs repaired-Boltz control,
and the extra-Boltz-samples PB-gated control.
python scripts/engines/a6_metrics.py SEED SCORES_A5.csv SCORES_A6.csv      (score_engine.py outputs of the A5 pilot run and the A6 run for that seed; run once per seed)
Before-values: Protenix = protenix_a2b_scores.csv + protenix_a2c_scores.csv; Boltz = 87-ligand a3_metrics draw (seed 7, sorted ligands) from poses_scored_val87b.csv + boltz_pb.csv.
Poses with no usable after-score (unmappable start, scoring error) count as PB failure, gated 0. Gated = LDDT-PLI if pb_status == 'pass' else 0.
Ligand-bootstrap CIs: 20,000 draws, seed 1."""
import sys, json, numpy as np, pandas as pd
seed = sys.argv[1]; files = sys.argv[2:]
rel = pd.read_csv("data/processed/validation_release_dates.csv").set_index("id")
LIGS = sorted(pd.read_csv("data/processed/validation_ligands.csv").id)
UN = np.array([pd.to_datetime(rel.loc[l, "release"]) > pd.Timestamp("2023-06-01") for l in LIGS])


def ci(x, n=20000):
    x = np.asarray(x, float); s = np.random.default_rng(1).choice(x, (n, len(x))).mean(1); return [round(float(v), 4) for v in np.percentile(s, [2.5, 97.5])]


def summ(x, mask=None):
    x = np.asarray(x, float); x = x if mask is None else x[mask]; return {"mean": round(float(x.mean()), 4), "ci": ci(x), "n": int(len(x))}


px = pd.concat([pd.read_csv(f"data/processed/engines/protenix_{k}_scores.csv") for k in ("a2b", "a2c")])
px["tag"] = "px_" + px["sample"].str.extract(r"sample_(\d+)")[0]
b = pd.read_csv("data/processed/poses_scored_val87b.csv"); b = b[b.arm == "unsteered"].copy(); b["sample"] = b["sample"].astype(str).str.replace("input_model_", "").astype(int)
pb = pd.read_csv("data/processed/engines/boltz_pb.csv"); pb["sample"] = pb.file.str.replace("input_model_", "").str.replace(".cif", "").astype(int)
b = b.merge(pb[["ligand", "sample", "pb_status"]], on=["ligand", "sample"], how="left"); b["tag"] = "bz_" + b["sample"].astype(str)


def draw(sd):
    rng = np.random.default_rng(sd); keep, extra = [], []
    for l in LIGS:
        bl = b[b.ligand == l].sort_values("sample"); i = rng.choice(len(bl), 10, replace=False); keep.append(bl.iloc[i]); extra.append(bl.drop(bl.index[i]))
    return pd.concat(keep), pd.concat(extra)


bz, _ = draw(7)
full = pd.concat([px[["ligand", "tag"]], bz[["ligand", "tag"]]]); full["arm"] = full.tag.str[:2]
before = pd.concat([px[["ligand", "tag", "lddt_pli", "pb_status"]], bz[["ligand", "tag", "lddt_pli", "pb_status"]]]).rename(columns={"lddt_pli": "l0", "pb_status": "p0"})
a = pd.concat([pd.read_csv(f) for f in files]); a["tag"] = a["sample"].str.extract(r"sample_((?:px|bz)_\d+)")[0]
a = a.drop_duplicates(["ligand", "tag"])
d = full.merge(before, on=["ligand", "tag"], how="left").merge(a[["ligand", "tag", "lddt_pli", "pb_status"]].rename(columns={"lddt_pli": "l1", "pb_status": "p1"}), on=["ligand", "tag"], how="left")
d["p0pass"] = d.p0 == "pass"; d["p1pass"] = (d.p1 == "pass") & d.l1.notna()
d["g0"] = np.where(d.p0pass, d.l0, 0.0); d["g1"] = np.where(d.p1pass, d.l1, 0.0)
d.to_csv(f"data/processed/engines/bioemu2_a6_seed{seed}_per_pose.csv", index=False)
out = {"seed": seed, "n_px": int((d.arm == "px").sum()), "n_bz": int((d.arm == "bz").sum()), "n_px_scored_after": int(d[d.arm == "px"].l1.notna().sum()), "n_bz_scored_after": int(d[d.arm == "bz"].l1.notna().sum())}
L = {}
for arm in ("px", "bz"):
    s = d[d.arm == arm]
    L[arm] = s.groupby("ligand").agg(g0=("g0", "mean"), g1=("g1", "mean")).reindex(LIGS)
res = {}
for name, mask in (("ALL87", np.ones(len(LIGS), bool)), ("UNSEEN", UN)):
    o = {}
    sp = d[(d.arm == "px") & d.ligand.isin(np.array(LIGS)[mask])]
    o["i_px_pb_pass_after"] = round(float(sp.p1pass.mean()), 4); o["px_pb_pass_before"] = round(float(sp.p0pass.mean()), 4)
    good = sp[sp.p0pass & sp.l1.notna()]; o["ii_dLDDT_on_prior_pass_pooled"] = round(float((good.l1 - good.l0).mean()), 4)
    o["ii_dLDDT_on_prior_pass_ligand"] = summ(good.assign(dl=good.l1 - good.l0).groupby("ligand").dl.mean().values)
    o["px_raw_before_after"] = [round(float(sp[sp.l1.notna()].l0.mean()), 4), round(float(sp[sp.l1.notna()].l1.mean()), 4)]
    o["iii_px_repaired_gated_minus_boltz_unrepaired"] = summ((L["px"].g1 - L["bz"].g0).values, mask)
    o["gated_px_before_after"] = [round(float(L["px"].g0[mask].mean()), 4), round(float(L["px"].g1[mask].mean()), 4)]
    o["gated_bz_before_after"] = [round(float(L["bz"].g0[mask].mean()), 4), round(float(L["bz"].g1[mask].mean()), 4)]
    o["px_repair_gain_gated"] = summ((L["px"].g1 - L["px"].g0).values, mask)
    o["bz_repair_gain_gated"] = summ((L["bz"].g1 - L["bz"].g0).values, mask)
    o["bz_pb_pass_before_after"] = [round(float(d[(d.arm == "bz") & d.ligand.isin(np.array(LIGS)[mask])].p0pass.mean()), 4), round(float(d[(d.arm == "bz") & d.ligand.isin(np.array(LIGS)[mask])].p1pass.mean()), 4)]
    o["DECISIVE_px_repaired_minus_bz_repaired"] = summ((L["px"].g1 - L["bz"].g1).values, mask)
    c1 = o["i_px_pb_pass_after"] >= 0.80; c2 = o["ii_dLDDT_on_prior_pass_pooled"] >= -0.03
    t = o["iii_px_repaired_gated_minus_boltz_unrepaired"]; c3 = t["mean"] >= 0.03 and t["ci"][0] > 0
    o["PASS"] = {"i": bool(c1), "ii": bool(c2), "iii": bool(c3), "ALL_THREE": bool(c1 and c2 and c3)}
    dc = o["DECISIVE_px_repaired_minus_bz_repaired"]; o["decisive_verdict"] = "repaired Protenix beats repaired Boltz" if dc["ci"][0] > 0 else ("repaired Boltz beats repaired Protenix" if dc["ci"][1] < 0 else "repair helps, Protenix not shown to matter (CI includes 0)")
    res[name] = o
out["by_subset"] = res

# ---- extra-Boltz-samples control (A4/A2c convention): gated union oracle gain, repaired and unrepaired Protenix vs 10 extra Boltz samples ----
def gated_max(df, lcol, pcol):
    p = df[df[pcol] == "pass"][lcol]; return float(p.max()) if len(p) else 0.0


ctl = {}
for sd in (7, 11):
    keep, extra = draw(sd); rows = []
    for l in LIGS:
        b10 = keep[keep.ligand == l]; bx = extra[extra.ligand == l]; e1 = d[(d.arm == "px") & (d.ligand == l)]
        g_b = gated_max(b10, "lddt_pli", "pb_status"); g_x = gated_max(bx, "lddt_pli", "pb_status")
        rep = gated_max(e1.rename(columns={"l1": "L", "p1": "P"}).assign(P=lambda x: np.where(x.p1pass, "pass", "fail")), "L", "P")
        unr = gated_max(e1.rename(columns={"l0": "L", "p0": "P"}), "L", "P")
        rows.append(dict(ligand=l, rep=max(g_b, rep) - g_b, unrep=max(g_b, unr) - g_b, ctl=max(g_b, g_x) - g_b))
    r = pd.DataFrame(rows).set_index("ligand").reindex(LIGS)
    ctl[f"seed{sd}"] = {nm: {"repairedPx_gain": summ(r.rep.values, m), "unrepairedPx_gain": summ(r.unrep.values, m), "extraBoltz_gain": summ(r.ctl.values, m),
                             "repaired_minus_ctl": summ((r.rep - r.ctl).values, m), "unrepaired_minus_ctl": summ((r.unrep - r.ctl).values, m)} for nm, m in (("ALL87", np.ones(len(LIGS), bool)), ("UNSEEN", UN))}
out["extra_boltz_control"] = ctl
json.dump(out, open(f"data/processed/engines/bioemu2_a6_seed{seed}_metrics.json", "w"), indent=1); print(json.dumps(out, indent=1))
