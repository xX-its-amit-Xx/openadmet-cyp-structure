"""Post-hoc re-score of every saved CYP3A4 prediction variant against the released truth (re-scoring only, no model runs).
Inputs (already scored by pm_pool.py / pm_select.py): C:/Temp/cyp_structure/pm/pool_scores.csv, data/processed/postmortem/per_ligand.csv,
data/processed/pxr_post/pool_scores.csv. Outputs: data/processed/posthoc/*.csv. python -P scripts/postmortem/posthoc_cyp.py"""
import numpy as np, pandas as pd
from pathlib import Path
ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data/processed/posthoc"; OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(20261119)
LIVE = ["OCNT-2312554","OCNT-2313038","OCNT-2313300","OCNT-2313397","OCNT-2313429","OCNT-2395328","OCNT-2395415","OCNT-2395457","OCNT-2395503","OCNT-2395712"]

def boot(v, n=10000):
    v = np.asarray(v, float); idx = rng.integers(0, len(v), (n, len(v)))
    m = v[idx].mean(1); return v.mean(), *np.percentile(m, [2.5, 97.5])

def paired(a, b, n=10000):
    d = np.asarray(a, float) - np.asarray(b, float); idx = rng.integers(0, len(d), (n, len(d)))
    m = d[idx].mean(1); return d.mean(), *np.percentile(m, [2.5, 97.5])

ps = pd.read_csv("C:/Temp/cyp_structure/pm/pool_scores.csv")
pl = pd.read_csv(ROOT / "data/processed/postmortem/per_ligand.csv").set_index("id")
rows = []
for reading in ("repo", "mdl"):
    # one score per pose = best truth copy (copies are NCS-identical so this is ~ the same as the mean)
    pose = ps.groupby(["id", "engine", "pose"]).agg(s=(reading, "max"), pb=("pb_status", "first")).reset_index()
    pose.loc[(pose.engine == "boltz2") & (pose.pb != "pass"), "s_gated"] = 0.0   # a PB failure zeroes the portal score
    pose["s_gated"] = pose["s_gated"].fillna(pose["s"])
    # engine-level: expected score of a random pick, gated random pick, per-ligand oracle
    for eng, g in pose.groupby("engine"):
        for kind, f in (("random pick (PB-gated)", lambda x: x.s_gated.mean()), ("random pick, PB-pass only", lambda x: x[x.pb.isin(["pass", np.nan]) | (x.engine != "boltz2")].s.mean()), ("oracle (best pose)", lambda x: x.s.max())):
            per = g.groupby("id").apply(f)
            m, lo, hi = boot(per.reindex(pl.index).values)
            ml, llo, lhi = boot(per.reindex(LIVE).values)
            rows.append(dict(reading=reading, model=eng, variant=kind, n_poses_per_lig=g.groupby("id").size().mean(), mean20=m, lo20=lo, hi20=hi, mean_live10=ml))
    sel = {"shipped (Boltz-2, Chamfer to 8 refs, PB-gated)": f"shipped_{reading}", "selector, refs = Protenix only": f"sel_px4_{reading}",
           "selector, refs = all 8": f"sel_all8_{reading}", "selector, refs = Protenix-v2 only": f"sel_pv2_4_{reading}",
           "Boltz-2 pool mean (random pick)": f"pool_mean_{reading}", "Boltz-2 pool mean, PB-pass only": f"pool_mean_pbpass_{reading}",
           "Boltz-2 pool oracle (any)": f"oracle_any_{reading}", "Boltz-2 pool oracle (PB-pass)": f"oracle_pb_{reading}",
           "reference-set mean (Protenix+v2 random pick)": f"ref_mean_{reading}", "reference-set oracle": f"ref_oracle_{reading}",
           "best Boltz-2 pose": f"best_boltz2_{reading}", "best Protenix pose": f"best_protenix_{reading}", "best Protenix-v2 pose": f"best_protenix_v2_{reading}"}
    for name, col in sel.items():
        m, lo, hi = boot(pl[col].values); rows.append(dict(reading=reading, model="selectors/pools", variant=name, mean20=m, lo20=lo, hi20=hi, mean_live10=pl.loc[LIVE, col].mean()))
    # union oracle across the three engines
    best3 = pose.groupby(["id"]).s.max(); m, lo, hi = boot(best3.reindex(pl.index).values)
    rows.append(dict(reading=reading, model="all 3 engines", variant="union oracle", mean20=m, lo20=lo, hi20=hi, mean_live10=best3.reindex(LIVE).mean()))
T = pd.DataFrame(rows); T.to_csv(OUT / "cyp_variant_scores.csv", index=False)

# paired contrasts (repo reading): which choice mattered
pc = []
def P(name, a, b): m, lo, hi = paired(a, b); pc.append(dict(contrast=name, mean_diff=m, lo=lo, hi=hi, n=len(a), wins=int((np.asarray(a) > np.asarray(b)).sum()), losses=int((np.asarray(a) < np.asarray(b)).sum())))
P("shipped - Boltz-2 PB-pass pool mean (selection value)", pl.shipped_repo, pl.pool_mean_pbpass_repo)
P("selector Protenix-only refs - shipped (8 refs)", pl.sel_px4_repo, pl.shipped_repo)
P("selector Protenix-v2-only refs - shipped", pl.sel_pv2_4_repo, pl.shipped_repo)
P("Boltz-2 oracle - shipped (selection headroom)", pl.oracle_pb_repo, pl.shipped_repo)
P("reference mean (random Protenix pick) - Boltz-2 pool mean", pl.ref_mean_repo, pl.pool_mean_repo)
P("best Protenix - best Boltz-2 (oracle vs oracle)", pl.best_protenix_repo, pl.best_boltz2_repo)
P("best Protenix-v2 - best Boltz-2 (oracle vs oracle)", pl.best_protenix_v2_repo, pl.best_boltz2_repo)
pd.DataFrame(pc).to_csv(OUT / "cyp_paired_contrasts.csv", index=False)

# PXR structure track: per-model mean over the 184 crystals (gating: errors -> 0), best-per-ligand oracle, and the shared-engine view
px = pd.read_csv(ROOT / "data/processed/pxr_post/pool_scores.csv")
px["s"] = px.lddt_pli.fillna(0.0)
R = []
for mdl, g in px.groupby("model"):
    m, lo, hi = boot(g.s.values); R.append(dict(model=mdl, n_ligands=g.sid.nunique(), mean=m, lo=lo, hi=hi))
PXR = pd.DataFrame(R).sort_values("mean", ascending=False); PXR.to_csv(OUT / "pxr_structure_model_scores.csv", index=False)
# common-ligand comparison among models covering all 184
full = [m for m, g in px.groupby("model") if g.sid.nunique() == 184]
wide = px[px.model.isin(full)].pivot_table(index="sid", columns="model", values="s", aggfunc="max")
rank_rows = []
for mdl in full:
    m, lo, hi = boot(wide[mdl].values); rank_rows.append(dict(model=mdl, mean184=m, lo=lo, hi=hi, wins_vs_best_other=int((wide[mdl] >= wide.drop(columns=mdl).max(1)).sum())))
pd.DataFrame(rank_rows).sort_values("mean184", ascending=False).to_csv(OUT / "pxr_structure_full184.csv", index=False)
print(T.round(4).to_string()); print(pd.DataFrame(pc).round(4).to_string()); print(PXR.round(4).to_string())
print(pd.DataFrame(rank_rows).sort_values("mean184", ascending=False).round(4).to_string())
