"""F1/F2/F3/F7/F8 numbers: submitted score, pool oracle & rank under the shipped selector, per-engine best, PB, reference-set agreement,
rotation vs translation. Both LDDT-PLI readings. Output: D:/cyp_scratch/pm/select_per_ligand.csv, D:/cyp_scratch/pm/pose_table.csv
python -P scripts/postmortem/pm_select.py"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from pm_core import *
import pandas as pd
from scipy.stats import spearmanr
from cypstruct.xengine import chamfer, in_heme_frame

PS = pd.read_csv("D:/cyp_scratch/pm/pool_scores.csv")
XE = pd.read_csv(ROOT / "data/processed/xeng_drop.csv").rename(columns={"ligand": "id", "sample": "pose"})
rep = json.load(open(ROOT / "data/processed/submission_report_droppb.json"))["selection"]["pb_filter"]["per_ligand"]
SHIP = {k: v["chosen_sample"] for k, v in rep.items()}
GEOM = pd.read_csv("D:/cyp_scratch/pm/geom_per_ligand.csv").set_index("id")
BOARD = pd.read_csv("D:/cyp_scratch/pm/board_percompound_matrix.csv", index_col=0)
LIVE = ["OCNT-2312554","OCNT-2313038","OCNT-2313300","OCNT-2313397","OCNT-2313429","OCNT-2395328","OCNT-2395415","OCNT-2395457","OCNT-2395503","OCNT-2395712"]

# pose-level table: best over truth copies, per reading
agg = PS.groupby(["id", "engine", "pose"]).agg(repo=("repo", "max"), mdl=("mdl", "max"), bisy=("bisy", "min"), lp=("lp", "max"),
                                               pb_status=("pb_status", "first"), pb_failed=("pb_failed", "first")).reset_index()
agg = agg.merge(XE[["id", "pose", "xeng"]], on=["id", "pose"], how="left")

def kabsch_info(mdl, ref_cx, perm):
    A = mdl.lig_xyz[:len(perm)]; B = ref_cx.lig_xyz[perm]
    R, t, rm_fit = P.kabsch(A, B)
    ang = float(np.degrees(np.arccos(np.clip((np.trace(R) - 1) / 2, -1, 1))))
    raw = float(np.sqrt(((A - B) ** 2).sum(1).mean()))
    cen = float(np.linalg.norm(A.mean(0) - B.mean(0)))
    return raw, cen, ang, float(rm_fit)

rows, heme_xyz = [], {}
for oc in IDS:
    copies = load_truth(oc); pc = [c for c in copies if c.name == GEOM.loc[oc, "primary_copy"]][0]
    Mt = to_heme_frame_transform(pc.cx); truth_h = pc.cx.lig_xyz @ Mt[0].T + Mt[1]
    a = agg[agg.id == oc].copy()
    # heme-frame ligand coordinates of every pose (for Chamfer + reference recomputation)
    for r in a.itertuples():
        m = P.load_structure(Path("D:/cyp_scratch/pm/pool_pdb") / oc / f"{r.engine}__{r.pose}.pdb", ligand_code="LIG")
        heme_xyz[(oc, r.engine, r.pose)] = in_heme_frame(m)
    b = a[a.engine == "boltz2"].copy(); refs = a[a.engine != "boltz2"]
    ref_xyz = [heme_xyz[(oc, r.engine, r.pose)] for r in refs.itertuples()]
    b["xeng_re"] = [np.mean([chamfer(heme_xyz[(oc, "boltz2", p)], x) for x in ref_xyz]) for p in b.pose]
    pe = refs[refs.engine == "protenix"]; pv = refs[refs.engine == "protenix_v2"]
    b["xeng_px"] = [np.mean([chamfer(heme_xyz[(oc, "boltz2", p)], heme_xyz[(oc, "protenix", q)]) for q in pe.pose]) for p in b.pose]
    b["xeng_pv2"] = [np.mean([chamfer(heme_xyz[(oc, "boltz2", p)], heme_xyz[(oc, "protenix_v2", q)]) for q in pv.pose]) for p in b.pose]
    b["chamfer_truth"] = [chamfer(heme_xyz[(oc, "boltz2", p)], truth_h) for p in b.pose]
    b["pb_pass"] = b.pb_status == "pass"
    ship = SHIP[oc]
    rec = dict(id=oc, live=int(oc in LIVE), shipped=ship, n_pb_fail_pool=int((~b.pb_pass).sum()))
    # xeng rank (1 = best = lowest) among all 20 and among PB-passing
    b["rank_all"] = b.xeng.rank(method="min"); bp = b[b.pb_pass].copy(); b["rank_pb"] = bp.xeng.rank(method="min")
    prefilter = b.loc[b.xeng.idxmin()]; rec["prefilter_pose"] = prefilter.pose; rec["prefilter_pb"] = prefilter.pb_status
    rec["prefilter_failed_checks"] = prefilter.pb_failed; rec["xeng_recompute_corr"] = float(np.corrcoef(b.xeng, b.xeng_re)[0, 1])
    rec["pb_failed_checks_pool"] = ";".join(sorted({c for s in b.pb_failed.dropna() for c in str(s).split(";") if c}))
    for rd in ("repo", "mdl"):
        s = b.set_index("pose")[rd]; sp = b.set_index("pose")["pb_pass"]
        rec[f"shipped_{rd}"] = s[ship]; rec[f"pool_mean_{rd}"] = s.mean(); rec[f"pool_mean_pbpass_{rd}"] = s[sp].mean()
        o_any = s.idxmax(); o_pb = s[sp].idxmax()
        rec[f"oracle_any_{rd}"] = s[o_any]; rec[f"oracle_any_pose_{rd}"] = o_any; rec[f"oracle_any_pb_{rd}"] = b.set_index("pose").pb_status[o_any]
        rec[f"oracle_pb_{rd}"] = s[o_pb]; rec[f"oracle_pb_pose_{rd}"] = o_pb
        rec[f"oracle_rank_all_{rd}"] = float(b.set_index("pose").rank_all[o_pb]); rec[f"oracle_rank_pb_{rd}"] = float(b.set_index("pose").rank_pb[o_pb])
        rec[f"shipped_rank_among_true_{rd}"] = float(s[sp].rank(ascending=False, method="min")[ship])      # 1 = best pose in PB-pass pool
        rec[f"n_poses_ge_shipped_{rd}"] = int((s[sp] > s[ship] + 1e-9).sum())
        rec[f"prefilter_{rd}"] = 0.0 if prefilter.pb_status != "pass" else s[prefilter.pose]
        rec[f"rho_xeng_true_{rd}"] = float(spearmanr(-b.xeng, b[rd])[0])                       # + = selector ranks truth-closer poses higher
        rec[f"oracle_xeng_gap_{rd}"] = float(b.set_index("pose").xeng[o_pb] - b.set_index("pose").xeng[ship])
        rec[f"F1_generation_miss_{rd}"] = int(rec[f"oracle_pb_{rd}"] < 0.5)
        rec[f"F2_selection_miss_{rd}"] = int(rec[f"oracle_pb_{rd}"] >= 0.6 and rec[f"oracle_pb_{rd}"] - rec[f"shipped_{rd}"] > 0.1 and rec[f"oracle_rank_pb_{rd}"] > 3)
        for eng in ("protenix", "protenix_v2"):
            rec[f"best_{eng}_{rd}"] = refs[refs.engine == eng][rd].max()
        rec[f"best_boltz2_{rd}"] = rec[f"oracle_any_{rd}"]
        rec[f"ref_oracle_{rd}"] = refs[rd].max(); rec[f"ref_mean_{rd}"] = refs[rd].mean()
        # alternative selectors (post hoc, F3): reference set variants
        for nm, col in (("all8", "xeng_re"), ("px4", "xeng_px"), ("pv2_4", "xeng_pv2")):
            pick = bp.assign(v=b.loc[bp.index, col]).sort_values("v").pose.iloc[0]
            rec[f"sel_{nm}_{rd}"] = s[pick]
        rec[f"engine_best_vs_board_max_{rd}"] = np.nan
    # F3 consensus tightness
    pr = [chamfer(x, y) for i, x in enumerate(ref_xyz) for y in ref_xyz[i + 1:]]
    rec["ref_pairwise_chamfer_median"] = float(np.median(pr)); rec["ref_to_truth_chamfer_median"] = float(np.median([chamfer(x, truth_h) for x in ref_xyz]))
    rec["shipped_to_truth_chamfer"] = float(b.set_index("pose").chamfer_truth[ship]); rec["pool_best_chamfer_truth"] = float(b.chamfer_truth.min())
    rec["pool_chamfer_truth_median"] = float(b.chamfer_truth.median())
    # rotation vs translation for the shipped pose (primary copy, heme frame)
    mdl = P.load_structure(SUB / f"{oc}.pdb", ligand_code="LIG"); Mm = to_heme_frame_transform(mdl)
    mh = mdl.transformed(*Mm); rh = pc.cx.transformed(*Mt); perm = P.best_ligand_mapping("", mh, rh)
    raw, cen, ang, fit = kabsch_info(mh, rh, perm)
    rec.update(shipped_heme_frame_rmsd=raw, shipped_centroid_err=cen, shipped_rotation_err_deg=ang, shipped_internal_rmsd=fit)
    # board columns (scores of the 38 final-board entrants; no poses are public)
    rec["board_best_entrant"] = float(BOARD.loc[oc].max()); rec["board_median"] = float(BOARD.loc[oc].median()); rec["board_top1_dargason"] = float(BOARD.loc[oc, "dargason"])
    rows.append(rec); print(oc, round(rec["shipped_repo"], 3), round(rec["oracle_pb_repo"], 3), rec["oracle_rank_pb_repo"], flush=True)
out = pd.DataFrame(rows)
out.to_csv("D:/cyp_scratch/pm/select_per_ligand.csv", index=False)
agg.to_csv("D:/cyp_scratch/pm/pose_table.csv", index=False)
import pickle; pickle.dump(heme_xyz, open("D:/cyp_scratch/pm/heme_xyz.pkl", "wb"))
