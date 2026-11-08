#!/usr/bin/env python
"""Build the static CYP3A4 post-mortem page (FINDING 056).

    python scripts/viz/build_postmortem.py [--bundles D:/cyp_scratch/cyp_postmortem]
                                           [--out D:/cyp_scratch/dashboard_pm]

Inputs : data/processed/postmortem/*.csv  (committed)
         <bundles>/<OCNT-id>/{truth,submitted,oracle[,oracle_mdl]}.pdb, top_in_pool_by_engine/*.pdb,
         meta.json  (NOT committed; produced by scripts/postmortem/pm_bundle.py)
Output : <out>/postmortem.html            page, all tables/maps inlined
         <out>/data/<id>.js               pocket-trimmed structures for the viewers (script-tag
                                          loaded so the page works from file://)
         <out>/structures/<id>/*.pdb      full files for the download links
The only network fetch at runtime is the pinned 3Dmol.js (jsdelivr, 2.4.2).
"""
import argparse, json, math, shutil
from pathlib import Path
import numpy as np
import pandas as pd

REPO = Path(__file__).resolve().parents[2]
PM = REPO / "data/processed/postmortem"
TEMPLATE = Path(__file__).with_name("postmortem_template.html")

KEY_RES = [212, 213, 215, 304, 369]
FG = (205, 220)
BACKBONE = {"N", "CA", "C", "O"}
PANELS = ["truth", "submitted", "oracle"]


def nz(x):
    if x is None:
        return None
    try:
        if isinstance(x, float) and math.isnan(x):
            return None
    except Exception:
        pass
    if isinstance(x, (np.floating,)):
        x = float(x)
        return None if math.isnan(x) else round(x, 4)
    if isinstance(x, (np.integer,)):
        return int(x)
    return x


def trim_pdb(path, keep_pocket=10.0):
    """ATOM/HETATM only; residues within keep_pocket A of LIG/HEM (and F/G + key residues)
    keep every atom, the rest keep backbone only (enough for cartoon)."""
    lines = [l for l in Path(path).read_text().splitlines() if l.startswith(("ATOM", "HETATM"))]
    lines = [l for l in lines if l[76:78].strip() != "H"]

    def xyz(l):
        return (float(l[30:38]), float(l[38:46]), float(l[46:54]))

    het = np.array([xyz(l) for l in lines if l[17:20].strip() in ("LIG", "HEM")])
    keep_res = set()
    for l in lines:
        if l.startswith("ATOM"):
            r = int(l[22:26])
            if FG[0] <= r <= FG[1] or r in KEY_RES:
                keep_res.add((l[21], r))
    prot = [(l, np.array(xyz(l))) for l in lines if l.startswith("ATOM")]
    for l, p in prot:
        if (l[21], int(l[22:26])) in keep_res:
            continue
        if np.min(np.linalg.norm(het - p, axis=1)) <= keep_pocket:
            keep_res.add((l[21], int(l[22:26])))
    out = []
    for l in lines:
        if l.startswith("HETATM") or (l[21], int(l[22:26])) in keep_res or l[12:16].strip() in BACKBONE:
            out.append(l)
    return "\n".join(out) + "\nEND\n"


def lig_only(path):
    ls = [l for l in Path(path).read_text().splitlines()
          if l.startswith("HETATM") and l[17:20].strip() == "LIG" and l[76:78].strip() != "H"]
    return "\n".join(ls) + "\nEND\n"


def lig_centroid(path):
    pts = [(float(l[30:38]), float(l[38:46]), float(l[46:54])) for l in Path(path).read_text().splitlines()
           if l.startswith("HETATM") and l[17:20].strip() == "LIG" and l[76:78].strip() != "H"]
    return np.mean(pts, axis=0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundles", default="D:/cyp_scratch/cyp_postmortem")
    ap.add_argument("--out", default="D:/cyp_scratch/dashboard_pm")
    a = ap.parse_args()
    B, O = Path(a.bundles), Path(a.out)
    (O / "data").mkdir(parents=True, exist_ok=True)

    per = pd.read_csv(PM / "per_ligand.csv").set_index("id")
    val = pd.read_csv(PM / "validity_submitted_scores.csv").set_index("id")
    board = pd.read_csv(PM / "final_board_percompound_lddt_pli.csv", index_col=0)
    res = pd.read_csv(PM / "residue_error_map.csv")

    top_entry = board.mean().idxmax()
    ligands = []
    for lid in per.index:
        p, meta = per.loc[lid], json.load(open(B / lid / "meta.json"))
        be = meta["best_by_engine"]
        brow = board.loc[lid]
        d = dict(
            id=lid, short=lid.replace("OCNT-", ""), live=bool(p.live),
            cls=("Type II" if str(p.truth_class).startswith("type_II") else "Type I"),
            sub_cls={"type_II": "Type II", "type_I": "Type I", "peripheral": "Peripheral"}.get(p.submitted_class, str(p.submitted_class)),
            truth_fe=nz(p.truth_min_fe_dist), sub_fe=nz(p.submitted_min_fe_dist),
            resolution=nz(p.resolution), n_copies=nz(p.n_copies), chains=p.chains,
            lig_B=nz(p.lig_B_mean), copy_spread=nz(p.copy_spread_repo),
            shipped_repo=nz(p.shipped_repo), shipped_mdl=nz(p.shipped_mdl),
            pool_repo=nz(p.pool_mean_pbpass_repo), pool_mdl=nz(p.pool_mean_pbpass_mdl),
            oracle_repo=nz(p.oracle_pb_repo), oracle_mdl=nz(p.oracle_pb_mdl),
            oracle_pose_repo=p.oracle_pb_pose_repo, oracle_pose_mdl=p.oracle_pb_pose_mdl,
            oracle_rank_repo=nz(p.oracle_rank_pb_repo), oracle_rank_mdl=nz(p.oracle_rank_pb_mdl),
            shipped_pose=p.shipped, shipped_rank_repo=nz(p.shipped_rank_among_true_repo),
            bisy_sub=nz(val.loc[lid, "bisy_best_copy"]), bisy_oracle=nz(be["boltz2"]["bisy"]),
            bisy_px=nz(be["protenix"]["bisy"]), bisy_pv2=nz(be["protenix_v2"]["bisy"]),
            px_repo=nz(p.best_protenix_repo), pv2_repo=nz(p.best_protenix_v2_repo),
            px_mdl=nz(p.best_protenix_mdl), pv2_mdl=nz(p.best_protenix_v2_mdl),
            pb_sub=meta["shipped_pb"], pb_oracle="pass",
            pb_prefilter=p.prefilter_pb, pb_prefilter_checks=nz(p.prefilter_failed_checks),
            n_pb_fail=nz(p.n_pb_fail_pool),
            label_repo=p.label_repo, label_mdl=p.label_mdl,
            rot_err=nz(p.shipped_rotation_err_deg), cen_err=nz(p.shipped_centroid_err),
            admit=nz(p.f027_frac_poses_admitting), stereo_changed=bool(p.smiles_changed_post_submission),
            sub_stereo_ok=nz(p.submitted_stereo_matches_new_smiles), pool_stereo=nz(p.pool_frac_truth_stereo),
            board_top=nz(brow[top_entry]), board_best=nz(brow.max()), board_best_who=brow.idxmax(),
            board_median=nz(brow.median()), board_n=int(brow.shape[0]),
            board_rank_top=int((brow > brow[top_entry]).sum() + 1),
            f4=None,
        )
        ligands.append(d)

        # --- structures ---
        sd = O / "structures" / lid
        sd.mkdir(parents=True, exist_ok=True)
        files = {}
        for n in ["truth", "submitted", "oracle", "oracle_mdl"]:
            src = B / lid / f"{n}.pdb"
            if src.exists():
                shutil.copyfile(src, sd / f"{n}.pdb")
                files[n] = f"structures/{lid}/{n}.pdb"
        for eng in ["boltz2", "protenix", "protenix_v2"]:
            src = B / lid / "top_in_pool_by_engine" / f"{eng}.pdb"
            if src.exists():
                shutil.copyfile(src, sd / f"best_{eng}.pdb")
                files[f"best_{eng}"] = f"structures/{lid}/best_{eng}.pdb"
        d["files"] = files
        d["cen_err_oracle"] = nz(float(np.linalg.norm(lig_centroid(B / lid / "oracle.pdb") - lig_centroid(B / lid / "truth.pdb"))))
        js = {n: trim_pdb(B / lid / f"{n}.pdb") for n in PANELS}
        if "oracle_mdl" in files:
            js["oracle_mdl"] = trim_pdb(B / lid / "oracle_mdl.pdb")
        js["truth_lig"] = lig_only(B / lid / "truth.pdb")
        (O / "data" / f"{lid}.js").write_text(
            f'window.PM_STRUCT=window.PM_STRUCT||{{}};window.PM_STRUCT[{json.dumps(lid)}]={json.dumps(js)};',
            encoding="utf-8")

    # --- residue map ---
    rmin, rmax = int(res.resnum.min()), int(res.resnum.max())
    rm = {"rmin": rmin, "rmax": rmax, "ids": list(per.index), "ca": [], "sc": [], "bfac": []}
    for lid in per.index:
        g = res[res.id == lid].set_index("resnum")
        ca = [nz(g.ca_disp.get(r)) for r in range(rmin, rmax + 1)]
        sc = [nz(g.sc_rmsd.get(r)) for r in range(rmin, rmax + 1)]
        rm["ca"].append(ca); rm["sc"].append(sc)
    nm = res.drop_duplicates("resnum").set_index("resnum").resname
    rm["names"] = [str(nm.get(r, "")).capitalize() for r in range(rmin, rmax + 1)]
    keyres = {}
    for r in KEY_RES:
        g = res[res.resnum == r]
        keyres[r] = dict(name=str(g.resname.iloc[0]),
                         mean_ca=nz(g.ca_disp.mean()), mean_sc=nz(g.sc_rmsd.mean()),
                         per={row.id: [nz(row.ca_disp), nz(row.sc_rmsd)] for row in g.itertuples()})
    regions = {}
    for name, (lo, hi) in {"F/G loop 205-220": FG, "B-C 99-120": (99, 120), "I-helix 296-316": (296, 316)}.items():
        g = res[(res.resnum >= lo) & (res.resnum <= hi)]
        regions[name] = [nz(g.ca_disp.mean()), nz(g.sc_rmsd.mean())]
    regions["heme pocket"] = [nz(res[res.in_heme_pocket == 1].ca_disp.mean()), nz(res[res.in_heme_pocket == 1].sc_rmsd.mean())]
    regions["ligand pocket"] = [nz(res[res.in_lig_pocket == 1].ca_disp.mean()), nz(res[res.in_lig_pocket == 1].sc_rmsd.mean())]

    live = per.live == 1
    summary = dict(
        top_entry=top_entry, top_entry_mean20=nz(board[top_entry].mean()),
        n=len(ligands), n_live=int(live.sum()),
        mean_shipped_repo=nz(per.shipped_repo.mean()), mean_shipped_mdl=nz(per.shipped_mdl.mean()),
        live_shipped_repo=nz(per.shipped_repo[live].mean()), live_shipped_mdl=nz(per.shipped_mdl[live].mean()),
        mean_oracle_repo=nz(per.oracle_pb_repo.mean()), mean_pool_repo=nz(per.pool_mean_pbpass_repo.mean()),
        board_live=0.4326, board_live_se=0.0488,
        top_live_mean=nz(board.loc[[i for i in per.index if per.live[i] == 1], top_entry].mean()),
    )
    blob = dict(ligands=ligands, resmap=rm, keyres=keyres, regions=regions, summary=summary,
                key_res=KEY_RES, fg=list(FG))
    html = TEMPLATE.read_text(encoding="utf-8").replace("/*__DATA__*/", "window.PM=" + json.dumps(blob) + ";")
    (O / "postmortem.html").write_text(html, encoding="utf-8")
    size = sum(f.stat().st_size for f in O.rglob("*") if f.is_file()) / 1e6
    print(f"wrote {O/'postmortem.html'}  ({len(ligands)} ligands, {size:.1f} MB total in folder)")


if __name__ == "__main__":
    main()
