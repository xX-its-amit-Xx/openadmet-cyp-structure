"""Assemble data/processed/postmortem/per_ligand.csv and print the summary numbers used in FINDING 056."""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; rng = np.random.default_rng(56)
S = pd.read_csv("D:/cyp_scratch/pm/select_per_ligand.csv"); G = pd.read_csv("D:/cyp_scratch/pm/geom_per_ligand.csv")
H = pd.read_csv("D:/cyp_scratch/pm/truth_header.csv", header=None, usecols=[0, 1, 2, 3], names=["id", "resolution", "cc_mask", "cc_volume"])
for c in ("resolution", "cc_mask", "cc_volume"): H[c] = pd.to_numeric(H[c].astype(str).str.strip(), errors="coerce")
BM = pd.read_csv(ROOT / "data/processed/binding_mode_pred_drop.csv")[["id", "pred_mode"]]
F11 = pd.read_csv(ROOT / "data/processed/postmortem/f11_priors.csv")
RES = pd.read_csv(ROOT / "data/processed/postmortem/residue_error_map.csv")
d = S.merge(G, on="id").merge(H, on="id").merge(BM, on="id")
d["truth_class_strict2.6"] = d.truth_class
d["truth_class"] = np.where((d.truth_nearest_el == "N") & (d.truth_min_fe_dist <= 3.1), "type_II_cryoEM3.1", "type_I")
d["fe_N_gap_model_minus_truth"] = d.submitted_min_fe_dist - d.truth_min_fe_dist
def label(r, rd):
    o, s = r[f"oracle_pb_{rd}"], r[f"shipped_{rd}"]
    if r[f"F2_selection_miss_{rd}"]: return "F2_selection"
    if o < 0.5: return "F1_generation"
    if s >= 0.6: return "ok"
    return "F1/F2_borderline(oracle 0.5-0.6 or small gap)"
for rd in ("repo", "mdl"): d[f"label_{rd}"] = d.apply(lambda r: label(r, rd), axis=1)
a = F11[F11.kind == "A_top1_ligand_CYP3A4"].set_index("id"); b = F11[F11.kind == "B_top1_ligand_allP450"].set_index("id")
d["f11_top1_3a4_tanimoto"] = d.id.map(a.tanimoto); d["f11_top1_3a4_pdb"] = d.id.map(a.nbr_pdb); d["f11_top1_3a4_transfer_repo"] = d.id.map(a.transfer_repo)
d["f11_top1_p450_tanimoto"] = d.id.map(b.tanimoto); d["f11_top1_p450_transfer_repo"] = d.id.map(b.transfer_repo)
best = F11[F11.transfer_status == "ok"].groupby("id").transfer_repo.max(); d["f11_best_of_5_neighbours_repo"] = d.id.map(best)
# per-ligand residue error summaries
rs = RES.copy(); rs["fg"] = rs.regions.fillna("").str.contains("FG"); rs["bc"] = rs.regions.fillna("").str.contains("BC"); rs["ih"] = rs.regions.fillna("").str.contains("I_helix")
def agg(m, col): return RES.assign(m=m).query("m").groupby("id")[col].mean()
for nm, m in (("FG", rs.fg), ("BC", rs.bc), ("Ihelix", rs.ih), ("ligpocket", rs.in_lig_pocket == 1), ("hemepocket", rs.in_heme_pocket == 1)):
    d[f"ca_disp_{nm}"] = d.id.map(RES.assign(m=m).query("m").groupby("id").ca_disp.mean()); d[f"sc_rmsd_{nm}"] = d.id.map(RES.assign(m=m).query("m").groupby("id").sc_rmsd.mean())
d["sc_rmsd_all"] = d.id.map(RES.groupby("id").sc_rmsd.mean()); d["ca_disp_all"] = d.id.map(RES.groupby("id").ca_disp.mean())
d.round(4).to_csv(ROOT / "data/processed/postmortem/per_ligand.csv", index=False)

def ci(x):
    x = np.asarray(x, float); bs = [rng.choice(x, len(x)).mean() for _ in range(5000)]; return f"{x.mean():+.4f} [{np.percentile(bs,2.5):+.4f},{np.percentile(bs,97.5):+.4f}]"
live = d[d.live == 1]
for name, sub in (("ALL20", d), ("LIVE10", live)):
    print("=====", name)
    for rd in ("repo", "mdl"):
        print(f"[{rd}] shipped {sub[f'shipped_{rd}'].mean():.4f}  pool_mean_pbpass {sub[f'pool_mean_pbpass_{rd}'].mean():.4f}  oracle_pb {sub[f'oracle_pb_{rd}'].mean():.4f}  prefilter(0-if-fail) {sub[f'prefilter_{rd}'].mean():.4f}")
        print(f"   selection gain over random: {ci(sub[f'shipped_{rd}']-sub[f'pool_mean_pbpass_{rd}'])};  oracle headroom {ci(sub[f'oracle_pb_{rd}']-sub[f'shipped_{rd}'])};  PB gate effect {ci(sub[f'shipped_{rd}']-sub[f'prefilter_{rd}'])}")
        print(f"   loss budget: 1-shipped {1-sub[f'shipped_{rd}'].mean():.3f} = generation (1-oracle) {1-sub[f'oracle_pb_{rd}'].mean():.3f} + selection (oracle-shipped) {(sub[f'oracle_pb_{rd}']-sub[f'shipped_{rd}']).mean():.3f}")
        print("   labels:", sub[f"label_{rd}"].value_counts().to_dict(), " F1:", int(sub[f"F1_generation_miss_{rd}"].sum()), "F2:", int(sub[f"F2_selection_miss_{rd}"].sum()))
        print("   per-engine best:", {e: round(sub[f"best_{e}_{rd}"].mean(), 4) for e in ("boltz2", "protenix", "protenix_v2")}, " ref oracle", round(sub[f"ref_oracle_{rd}"].mean(), 4), " alt selectors all8/px4/pv2:", [round(sub[f"sel_{k}_{rd}"].mean(), 4) for k in ("all8", "px4", "pv2_4")])
        print("   within-ligand rho(selector, truth) mean", round(sub[f"rho_xeng_true_{rd}"].mean(), 3), " frac>0", round((sub[f'rho_xeng_true_{rd}'] > 0).mean(), 2), " oracle rank median", sub[f"oracle_rank_pb_{rd}"].median())
        for cls in ("truth_class", "pred_mode"):
            print("   by", cls, sub.groupby(cls).agg(n=("id", "size"), shipped=(f"shipped_{rd}", "mean"), mean=(f"pool_mean_pbpass_{rd}", "mean"), oracle=(f"oracle_pb_{rd}", "mean")).round(3).to_dict("index"))
print(d[["id", "live", "truth_class", "pred_mode", "submitted_class", "shipped_repo", "shipped_mdl", "oracle_pb_repo", "oracle_pb_mdl", "oracle_rank_pb_repo", "label_repo", "label_mdl"]].round(3).to_string())
print("labels differ between readings:", d[d.label_repo != d.label_mdl][["id", "label_repo", "label_mdl"]].to_string())
print("Fe-N gap model-truth", d[d.truth_class != "type_I"].fe_N_gap_model_minus_truth.describe().round(2).to_dict())
print("regions (mean over ligands):", {k: round(d[k].mean(), 2) for k in d.columns if k.startswith(("ca_disp_", "sc_rmsd_"))})
print("core CA fit", d.ca_core_fit_rmsd.median(), "rot err median", d.shipped_rotation_err_deg.median(), "centroid", d.shipped_centroid_err.median(), "internal", d.shipped_internal_rmsd.median())
print("F027 admit frac mean", d.f027_frac_poses_admitting.mean(), " ligands with <=0.2:", int((d.f027_frac_poses_admitting <= 0.2).sum()), " shipped min dist <2.2:", int((d.f027_min_dist_shipped < 2.2).sum()))
from scipy.stats import spearmanr
for c in ("f027_frac_poses_admitting", "ca_core_fit_rmsd", "sc_rmsd_ligpocket", "resolution", "lig_B_mean", "sc_rmsd_FG", "shipped_rotation_err_deg"):
    m = d[[c, "shipped_repo"]].dropna(); print("rho", c, "vs shipped_repo", round(spearmanr(m[c], m.shipped_repo)[0], 2), "n", len(m), "| vs oracle", round(spearmanr(d[[c, 'oracle_pb_repo']].dropna()[c], d[[c, 'oracle_pb_repo']].dropna().oracle_pb_repo)[0], 2))
