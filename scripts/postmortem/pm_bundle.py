"""Standardised per-ligand bundle for the dashboard builder, all structures in their OWN heme frame (Fe at origin, z = distal normal).
D:/cyp_scratch/cyp_postmortem/<ligand>/{truth.pdb, submitted.pdb, oracle.pdb, [oracle_mdl.pdb], top_in_pool_by_engine/<engine>.pdb, meta.json}
truth.pdb = primary truth chain (protein + heme + every LIG copy of that chain), hydrogens removed.  python -P scripts/postmortem/pm_bundle.py"""
import sys, json, shutil
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from pm_core import *
import pandas as pd

OUT = Path("D:/cyp_scratch/cyp_postmortem")
SEL = pd.read_csv("D:/cyp_scratch/pm/select_per_ligand.csv").set_index("id")
GEOM = pd.read_csv("D:/cyp_scratch/pm/geom_per_ligand.csv").set_index("id")
POSE = pd.read_csv("D:/cyp_scratch/pm/pose_table.csv")

def write_heme_frame(src_pdb, dst, keep_chain=None, cx=None):
    cx = cx or P.load_structure(src_pdb, ligand_code="LIG", assembly_chain=keep_chain)
    M, t = to_heme_frame_transform(cx)
    st = gemmi.read_structure(str(src_pdb)); st.remove_alternative_conformations(); st.remove_hydrogens()
    if keep_chain:
        for n in [c.name for c in st[0]]:
            if n != keep_chain: st[0].remove_chain(n)
        st.connections = gemmi.ConnectionList()
    for ch in st[0]:
        for r in ch:
            for a in r:
                p = M @ np.array([a.pos.x, a.pos.y, a.pos.z]) + t
                a.pos = gemmi.Position(*p)
    st.cell = gemmi.UnitCell(); st.spacegroup_hm = "P 1"
    Path(dst).parent.mkdir(parents=True, exist_ok=True); st.write_pdb(str(dst))

for oc in IDS:
    d = OUT / oc; d.mkdir(parents=True, exist_ok=True)
    s = SEL.loc[oc]; g = GEOM.loc[oc]; chain = g.primary_copy[0]
    write_heme_frame(TRUTH / f"{oc}.pdb", d / "truth.pdb", keep_chain=chain)
    write_heme_frame(SUB / f"{oc}.pdb", d / "submitted.pdb")
    pp = lambda eng, pose: Path("D:/cyp_scratch/pm/pool_pdb") / oc / f"{eng}__{pose}.pdb"
    write_heme_frame(pp("boltz2", s.oracle_pb_pose_repo), d / "oracle.pdb")
    if s.oracle_pb_pose_mdl != s.oracle_pb_pose_repo: write_heme_frame(pp("boltz2", s.oracle_pb_pose_mdl), d / "oracle_mdl.pdb")
    best = {}
    for eng in ("boltz2", "protenix", "protenix_v2"):
        q = POSE[(POSE.id == oc) & (POSE.engine == eng)]
        if eng == "boltz2": q = q[q.pb_status == "pass"]
        r = q.loc[q.repo.idxmax()]; best[eng] = dict(pose=r.pose, repo=float(r.repo), mdl=float(r.mdl), bisy=float(r.bisy), pb=str(r.pb_status))
        write_heme_frame(pp(eng, r.pose), d / "top_in_pool_by_engine" / f"{eng}.pdb")
    meta = dict(id=oc, frame="each file in its own heme frame (Fe origin, z distal normal, x toward propionates)",
                truth_source="openadmet/cyp-challenge-train-test@5ab9dd9d structures_unblinded", truth_primary_copy=g.primary_copy,
                truth_copies=g.copy_names, truth_chains=g.chains, note_copies="truth.pdb holds the primary chain only; other trimer chains/ligand copies are not exported",
                shipped_pose=s.shipped, scores={rd: dict(shipped=float(s[f"shipped_{rd}"]), pool_mean=float(s[f"pool_mean_{rd}"]), oracle_pb=float(s[f"oracle_pb_{rd}"]),
                                                           oracle_pose=s[f"oracle_pb_pose_{rd}"], oracle_rank_under_selector=float(s[f"oracle_rank_pb_{rd}"])) for rd in ("repo", "mdl")},
                readings="repo = repo LDDT-PLI (primary); mdl = counts model-only contacts (portal-replica CANDIDATE, unconfirmed)",
                best_by_engine=best, shipped_pb="pass", truth_min_fe_dist=float(g.truth_min_fe_dist), submitted_min_fe_dist=float(g.submitted_min_fe_dist),
                shipped_rotation_err_deg=float(s.shipped_rotation_err_deg), shipped_centroid_err=float(s.shipped_centroid_err),
                board_best_entrant=float(s.board_best_entrant), board_median=float(s.board_median), live_board=bool(s.live),
                top_entry_poses="not public; best-in-pool shown instead")
    json.dump(meta, open(d / "meta.json", "w"), indent=1)
    print(oc, "ok", flush=True)
