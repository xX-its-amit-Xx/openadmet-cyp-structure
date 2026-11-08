"""W9 step 5a: constraint metrics C1-C4, C6 for every truth structure and every pool pose. Resumable (cache pickle per unit).
python -P scripts/atlas/s5a_filter_metrics.py   -> D:/cyp_scratch/atlas/filter_metrics.csv (+ small copy in data/processed/atlas)"""
import sys, pickle
sys.path.insert(0, str(__import__("pathlib").Path(__file__).parent))
from common import *
from scipy.spatial import cKDTree

def metrics(prot_xyz, lig_xyz, lig_el, fe=None, sg=None):
    t = cKDTree(prot_xyz); d, _ = t.query(lig_xyz)
    near = set()
    for lst in t.query_ball_point(lig_xyz, 4.5): near.update(lst)
    m = dict(n_heavy=len(lig_xyz), min_d=float(d.min()), buried_frac=float((d <= 4.5).mean()), n_contact=len(near), density=len(near) / len(lig_xyz))
    if fe is not None:
        df = np.linalg.norm(lig_xyz - fe, axis=1); j = int(df.argmin()); m.update(fe_d=float(df[j]), fe_el=lig_el[j])
        if sg is not None:
            a, b = sg - fe, lig_xyz[j] - fe; m["sg_fe_x_angle"] = float(np.degrees(np.arccos(np.clip(a @ b / (np.linalg.norm(a) * np.linalg.norm(b)), -1, 1))))
    return m

def env_from(chain, het_heme=True, model=None):
    P_, fe, sg = [], None, None
    extra = [r for ch in model for r in ch if r.name == "HEM"] if model is not None else []
    for r in list(chain) + extra:
        if is_aa(r):
            P_ += [[a.pos.x, a.pos.y, a.pos.z] for a in r if a.element.name != "H"]
            if r.seqid.num == 442 and r.name == "CYS":
                for a in r:
                    if a.name.strip() == "SG": sg = np.array([a.pos.x, a.pos.y, a.pos.z])
        elif het_heme and r.name == "HEM":  # heme non-Fe atoms join the environment
            for a in r:
                if a.element.name.upper() == "FE": fe = np.array([a.pos.x, a.pos.y, a.pos.z])
                elif a.element.name != "H": P_.append([a.pos.x, a.pos.y, a.pos.z])
    return np.array(P_), fe, sg

def find_lig(model, name="LIG"):
    for ch in model:
        for r in ch:
            if r.name == name:
                yield ch, r

if __name__ == "__main__":
    CF = SC / "filter_cache"; CF.mkdir(exist_ok=True); rows = []
    pg = pd.read_csv(ROOT / "data/processed/postmortem/per_ligand.csv")
    # ---- truths
    for _, r in pg.iterrows():
        oc = r["id"]; ch, num = r.primary_copy[0], int(r.primary_copy[1:])
        st = prep(gemmi.read_structure(str(CYP_TRUTH / f"{oc}.pdb"))); c = st[0][ch]
        P_, fe, sg = env_from(c); res = [x for x in c if x.name == "LIG" and x.seqid.num == num][0]
        lx, le, _ = lig_atoms(res); rows.append(dict(challenge="CYP3A4", kind="truth", id=oc, pose=oc, **metrics(P_, lx, le, fe, sg)))
    for p in sorted(PXR_GT.glob("x*.pdb")):
        try:
            st = prep(gemmi.read_structure(str(p))); ch = next(c for c in st[0] if any(r.name == "LIG" for r in c))
            P_, _, _ = env_from(ch, False); res = max([x for x in ch if x.name == "LIG"], key=len)
            lx, le, _ = lig_atoms(res); rows.append(dict(challenge="PXR", kind="truth", id=p.stem, pose=p.stem, **metrics(P_, lx, le)))
        except Exception as ex:
            print("truth fail", p.stem, ex)
    # ---- CYP pool
    PS = pd.read_csv("D:/cyp_scratch/pm/pool_scores.csv"); PS = PS[PS.engine == "boltz2"]
    best = PS.groupby(["id", "pose"]).agg(repo=("repo", "max"), mdl=("mdl", "max"), pb_status=("pb_status", "first"), pb_failed=("pb_failed", "first")).reset_index()
    for _, b in best.iterrows():
        f = CYP_POOLPDB / b["id"] / f"boltz2__{b.pose}.pdb"
        try:
            st = prep(gemmi.read_structure(str(f))); m0 = st[0]
            P_, fe, sg = env_from(m0["A"], True, m0); ch, res = next(find_lig(m0)); lx, le, _ = lig_atoms(res)
            rows.append(dict(challenge="CYP3A4", kind="pool", id=b["id"], pose=b.pose, score_repo=b.repo, score_mdl=b.mdl, pb_status=b.pb_status, pb_failed=b.pb_failed, **metrics(P_, lx, le, fe, sg)))
        except Exception as ex:
            print("cyp pose fail", b.pose, repr(ex)[:80])
    # ---- PXR pool
    PP = pd.read_csv(ROOT / "data/processed/pxr_post/pool_scores.csv"); PP = PP[~PP.model.isin(["boltz1", "decaf"]) & PP.lddt_pli.notna()]
    man = pd.read_csv("D:/cyp_scratch/pxr_post/manifest.csv").set_index(["sid", "model"])
    for _, b in PP.iterrows():
        f = PXR_POOL / f"{b.model}__{b.sid.upper()}.pdb"
        try:
            st = prep(gemmi.read_structure(str(f))); m0 = st[0]
            P_, _, _ = env_from(m0["A"], False); ch, res = next(find_lig(m0)) if False else next(((c, r) for c in m0 for r in c if not is_aa(r) and r.name not in ("HOH", "WAT")))
            lx, le, _ = lig_atoms(res); extra = {}
            if (b.sid, b.model) in man.index: extra = dict(rmsd_to_medoid=man.loc[(b.sid, b.model), "rmsd_to_medoid"])
            rows.append(dict(challenge="PXR", kind="pool", id=b.sid, pose=b.model, score_repo=b.lddt_pli, **extra, **metrics(P_, lx, le)))
        except Exception as ex:
            print("pxr pose fail", b.sid, b.model, repr(ex)[:80])
    D = pd.DataFrame(rows); D.round(4).to_csv(SC / "filter_metrics.csv", index=False); print(D.groupby(["challenge", "kind"]).size())
