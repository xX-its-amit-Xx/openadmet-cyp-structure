"""Pre-registered conserved-water map experiment (docs/PREREG_water_map.md, FINDING 049).

Stages (all resumable; caches under data/processed/water_map/):
  build   waters table + per-structure grids (water numerator, ligand numerator, coverage)
  poses   crystal + 20 Boltz poses per validation ligand, in the common frame
  g1      gate G1 (hand the answer); writes g1.json, and tells whether G2 may run
  g2      gate G2 (only if G1 passed)
  all     build, poses, g1, g2 (g2 only if g1 passed)

Interpretation choices (the most literal reading; none tuned on outcomes):
  * common frame = chain A of 1TQN; superposition by CA of rigid_core residues matched by residue NUMBER
    (prediction numbering first shifted onto the crystal's by residue-name agreement, FINDING 021).
  * one observation per ENTRY: the chain of the entry's first row in cyp3a4_reference_geometry.parquet.
  * grid 0.5 A over a +-14 A cube about the reference Fe, zero beyond 14 A of the Fe; unit-peak Gaussian sigma 0.7 A.
  * coverage: a structure covers x if a protein heavy atom of its chain lies within 5 A of x.
  * 'structures' in the denominator = eligible ones (resolution <= 2.8, core RMSD <= 1.5) after LOLO exclusion.
  * W_occ (occupancy control score) = mean over all ligand heavy atoms of rho_l.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path("D:/Users/ashenoy00000/.windsurf/OpenADMET-cyp-structure")
sys.path.insert(0, str(ROOT / "src"))
sys.path.insert(0, str(ROOT / "scripts" / "cofold"))

OUT = ROOT / "data" / "processed" / "water_map"
OUT.mkdir(parents=True, exist_ok=True)
RCSB = ROOT / "data" / "reference" / "rcsb"
POOL = Path("D:/cyp_scratch/val87b_unsteered")
SIGMA, SPACING, HALF, RMAX = 0.7, 0.5, 14.0, 14.0
REF_PDB = "1TQN"
SEED = 20261011
GAUSS_CUT = 3.0 * SIGMA

HBOND_ELEM = {"N", "O"}


def grid_axes():
    ax = np.arange(-HALF, HALF + 1e-9, SPACING)
    return ax


def core_residues():
    return json.load(open("D:/cyp_scratch/rigid_core.json"))["core_residues"]


def ref_complex():
    from cypstruct import pose as P
    return P.load_structure(RCSB / f"{REF_PDB}.cif", assembly_chain="A")


def load_chain(pdb, chain, ligand_code=None):
    from cypstruct import pose as P
    return P.load_structure(RCSB / f"{pdb}.cif", ligand_code=ligand_code or None, assembly_chain=chain)


# ----------------------------------------------------------------------------
# build
# ----------------------------------------------------------------------------

def build():
    import gemmi
    from scipy.spatial import cKDTree
    from cypstruct import pose as P

    if (OUT / "grids.npz").exists() and (OUT / "waters.parquet").exists():
        print("build: cached")
        return
    geo = pd.read_parquet(ROOT / "data/processed/cyp3a4_reference_geometry.parquet")
    ents = geo.drop_duplicates("pdb_id", keep="first").reset_index(drop=True)
    ref = ref_complex()
    core = core_residues()
    fe0 = ref.fe
    ax = grid_axes()
    gx, gy, gz = np.meshgrid(ax, ax, ax, indexing="ij")
    grid = np.stack([gx.ravel(), gy.ravel(), gz.ravel()], 1) + fe0
    inside = np.linalg.norm(grid - fe0, axis=1) <= RMAX
    gtree = cKDTree(grid)

    wrows, srows = [], []
    N = len(ents)
    NUM = np.zeros((N, len(grid)), np.float32)
    LIG = np.zeros((N, len(grid)), np.float32)
    COV = np.zeros((N, len(grid)), np.float32)

    def splat(xyz):
        out = np.zeros(len(grid), np.float32)
        if len(xyz) == 0:
            return out
        t = cKDTree(xyz)
        lists = t.query_ball_tree(gtree, GAUSS_CUT)
        for i, idx in enumerate(lists):
            if not idx:
                continue
            d2 = ((grid[idx] - xyz[i]) ** 2).sum(1)
            out[idx] += np.exp(-d2 / (2 * SIGMA ** 2)).astype(np.float32)
        return out

    for k, e in enumerate(ents.itertuples()):
        pdb, chain, res = e.pdb_id, e.chain, float(e.resolution)
        rec = {"pdb": pdb, "chain": chain, "resolution": res, "ligand": e.ligand,
               "binding_class": e.binding_class, "idx": k}
        try:
            cx = load_chain(pdb, chain, e.ligand if e.ligand else None)
            if e.ligand == "":
                cx.lig_xyz = np.zeros((0, 3)); cx.lig_elem = []
            ali, rmsd, n = P.align_by_residue(cx, ref, resnums=core)
            R, t = None, None
        except Exception as ex:
            rec.update(core_rmsd=np.nan, n_core=0, status=f"load_fail:{ex}")
            srows.append(rec); continue
        rec.update(core_rmsd=float(rmsd), n_core=int(n))
        # recover the transform from the aligned fe/heme: redo kabsch on the paired CAs
        mca = {r: v for (_c, r), v in cx.ca().items()}
        rca = {r: v for (_c, r), v in ref.ca().items()}
        sh = sorted((set(mca) & set(rca)) & set(core))
        Rm, tm, _ = P.kabsch(np.array([mca[r] for r in sh]), np.array([rca[r] for r in sh]))
        eligible = (res <= 2.8) and (rmsd <= 1.5)
        rec["eligible"] = bool(eligible)
        rec["status"] = "ok" if eligible else ("res>2.8" if res > 2.8 else "core_rmsd>1.5")
        if rmsd > 1.5:
            srows.append(rec); continue

        st = gemmi.read_structure(str(RCSB / f"{pdb}.cif"))
        st.setup_entities()
        st.remove_alternative_conformations()
        st.remove_hydrogens()
        md = st[0]
        prot, prot_b = [], []
        polar_xyz = []
        waters = []
        for ch in md:
            for r in ch:
                nm = r.name.strip().upper()
                if nm in ("HOH", "DOD"):
                    if ch.name == chain:
                        for a in r:
                            if a.element.name.upper() == "O":
                                waters.append((a.pos.x, a.pos.y, a.pos.z, a.occ, a.b_iso, r.seqid.num))
                    continue
                info = gemmi.find_tabulated_residue(nm)
                is_aa = bool(info and info.is_amino_acid())
                for a in r:
                    el = a.element.name.upper()
                    p = (a.pos.x, a.pos.y, a.pos.z)
                    if is_aa and ch.name == chain:
                        prot.append(p); prot_b.append(a.b_iso)
                    if el in HBOND_ELEM:
                        polar_xyz.append(p)
        prot = np.array(prot); prot_b = np.array(prot_b)
        polar = np.array(polar_xyz)
        ptree = cKDTree(prot)
        poltree = cKDTree(polar)
        n_w = len(waters)
        kept = []
        for (x, y, z, occ, b, rn) in waters:
            w = np.array([x, y, z])
            near = ptree.query_ball_point(w, 8.0)
            medb = float(np.median(prot_b[near])) if near else np.nan
            idx = poltree.query_ball_point(w, 3.4)
            nh = sum(1 for i in idx if np.linalg.norm(polar[i] - w) >= 2.5)
            wf = w @ Rm.T + tm
            dfe = float(np.linalg.norm(wf - fe0))
            ok = (occ >= 0.5) and (b <= 1.5 * medb) and (nh >= 2) and (res <= 2.8)
            wrows.append({"pdb": pdb, "idx": k, "x": wf[0], "y": wf[1], "z": wf[2], "occ": occ, "B": b,
                          "medB8": medb, "n_hbond": nh, "d_fe": dfe, "kept": bool(ok and dfe <= RMAX)})
            if ok and dfe <= RMAX:
                kept.append(wf)
        rec["n_waters"] = n_w
        rec["n_kept_in14"] = len(kept)
        if eligible:
            NUM[k] = splat(np.array(kept)) if kept else 0
            protf = prot @ Rm.T + tm
            d, _ = cKDTree(protf).query(grid, distance_upper_bound=5.0)
            COV[k] = np.isfinite(d).astype(np.float32)
            if len(cx.lig_xyz):
                LIG[k] = splat(cx.lig_xyz @ Rm.T + tm)
        srows.append(rec)
        print(f"[{k+1}/{N}] {pdb} res={res} rmsd={rmsd:.2f} waters={n_w} kept14={len(kept)}", flush=True)

    pd.DataFrame(wrows).to_parquet(OUT / "waters.parquet")
    pd.DataFrame(srows).to_csv(OUT / "structures.csv", index=False)
    np.savez_compressed(OUT / "grids.npz", NUM=NUM, LIG=LIG, COV=COV, grid0=grid[0], fe0=fe0,
                        inside=inside)
    print("build done")


# ----------------------------------------------------------------------------
# poses
# ----------------------------------------------------------------------------

def butina_clusters():
    from rdkit import Chem, DataStructs
    from rdkit.Chem import AllChem
    from rdkit.ML.Cluster import Butina
    smi = json.load(open(ROOT / "data/reference/ligand_smiles.json"))
    names = sorted(smi)
    fps = [AllChem.GetMorganFingerprintAsBitVect(Chem.MolFromSmiles(smi[n]), 2, 2048) for n in names]
    dists = []
    for i in range(1, len(fps)):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i])
        dists.extend([1 - s for s in sims])
    cl = Butina.ClusterData(dists, len(fps), 0.6, isDistData=True)
    lab = {}
    for ci, c in enumerate(cl):
        for i in c:
            lab[names[i]] = ci
    return lab


def poses():
    if (OUT / "poses.pkl").exists():
        print("poses: cached"); return
    import pickle
    from cypstruct import pose as P
    from two_ligand_cofold import renumber_to_reference, load_crystal
    ref = ref_complex()
    core = core_residues()
    vl = pd.read_csv(ROOT / "data/processed/validation_ligands.csv")
    sc = pd.read_csv(ROOT / "data/processed/poses_scored_val87b.csv")
    sc = sc[sc.arm == "unsteered"].set_index(["ligand", "sample"])
    out, qc = {}, []
    for r in vl.itertuples():
        lid = r.id
        cr = load_crystal(r.pdb, lid)
        ali, rmsd, n = P.align_by_residue(cr, ref, resnums=core)
        qc.append({"ligand": lid, "kind": "crystal", "sample": "xtal", "core_rmsd": rmsd, "n": n})
        ent = {"crystal": (ali.lig_xyz.copy(), list(ali.lig_elem)), "poses": [], "lddt": [], "samples": []}
        for s in range(20):
            samp = f"input_model_{s}"
            f = POOL / f"{lid}__unsteered__s1" / f"{samp}.cif"
            cx = P.load_structure(f)
            cx, off, ident = renumber_to_reference(cx, ref)
            al, rm, nn = P.align_by_residue(cx, ref, resnums=core)
            qc.append({"ligand": lid, "kind": "pose", "sample": samp, "core_rmsd": rm, "n": nn,
                       "offset": off, "ident": ident, "n_lig": len(cx.lig_xyz)})
            ent["poses"].append((al.lig_xyz.copy(), list(al.lig_elem)))
            ent["lddt"].append(float(sc.loc[(lid, samp), "lddt_pli"]))
            ent["samples"].append(samp)
        out[lid] = ent
        print("pose", lid, flush=True)
    pd.DataFrame(qc).to_csv(OUT / "pose_qc.csv", index=False)
    pickle.dump(out, open(OUT / "poses.pkl", "wb"))


# ----------------------------------------------------------------------------
# maps / scoring
# ----------------------------------------------------------------------------

class Maps:
    def __init__(self):
        from scipy.interpolate import RegularGridInterpolator
        z = np.load(OUT / "grids.npz")
        self.NUM, self.LIG, self.COV = z["NUM"], z["LIG"], z["COV"]
        self.fe0 = z["fe0"]
        self.ax = grid_axes()
        self.shape = (len(self.ax),) * 3
        st = pd.read_csv(OUT / "structures.csv")
        self.st = st
        self.elig = np.zeros(self.NUM.shape[0], bool)
        self.elig[st.idx.values] = st.eligible.fillna(False).astype(bool).values
        geo = pd.read_parquet(ROOT / "data/processed/cyp3a4_reference_geometry.parquet")
        self.pdb_ligs = geo.groupby("pdb_id").ligand.apply(lambda s: set(x for x in s if x)).to_dict()
        self.pdbs = np.empty(self.NUM.shape[0], object); self.pdbs[st.idx.values] = st.pdb.values
        self.clusters = butina_clusters()
        self._interp = RegularGridInterpolator

    def excluded(self, lig):
        """Entries containing lig or any ligand of its Butina 0.6 cluster."""
        cl = self.clusters.get(lig)
        bad = {lig}
        if cl is not None:
            bad |= {n for n, c in self.clusters.items() if c == cl}
        m = np.array([bool(self.pdb_ligs.get(p, set()) & bad) for p in self.pdbs])
        return m

    def maps(self, lig):
        keep = self.elig & ~self.excluded(lig)
        cov = self.COV[keep].sum(0)
        with np.errstate(divide="ignore", invalid="ignore"):
            rw = np.where(cov > 0, self.NUM[keep].sum(0) / cov, 0.0)
            rl = np.where(cov > 0, self.LIG[keep].sum(0) / cov, 0.0)
        return (rw.reshape(self.shape).astype(np.float64), rl.reshape(self.shape).astype(np.float64),
                int(keep.sum()))

    def interp(self, vol):
        return self._interp(tuple(self.ax + self.fe0[i] for i in range(3)), vol, bounds_error=False, fill_value=0.0)

    def rel(self, xyz):
        return xyz - self.fe0


def w_score(rho_at, elems):
    """W = (sum_{N,O} rho - 1.0*sum_C rho) / n_heavy; plus reward-only / penalty-only variants."""
    el = np.array([e.upper() for e in elems])
    no = np.isin(el, ["N", "O"]); c = el == "C"
    n = len(el)
    rew = rho_at[no].sum() / n
    pen = rho_at[c].sum() / n
    return rew - pen, rew, -pen


def rand_rotations(n, rng):
    from scipy.spatial.transform import Rotation
    return Rotation.random(n, random_state=rng).as_matrix()


def pct_rank(crystal, poses):
    """percentile of crystal among {crystal} U poses, ties half: fraction of the others strictly below + half ties."""
    p = np.asarray(poses)
    return (np.sum(p < crystal) + 0.5 * np.sum(p == crystal)) / len(p)


def boot_ci(vals, fn=np.mean, n=4000, seed=1):
    rng = np.random.default_rng(seed)
    v = np.asarray(vals)
    b = [fn(v[rng.integers(0, len(v), len(v))]) for _ in range(n)]
    return float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))


def spearman(a, b):
    from scipy.stats import spearmanr
    r = spearmanr(a, b)[0]
    return 0.0 if np.isnan(r) else float(r)


def g1():
    import pickle
    from scipy.stats import wilcoxon, rankdata
    M = Maps()
    P_ = pickle.load(open(OUT / "poses.pkl", "rb"))
    rng = np.random.default_rng(SEED)
    NROT = 2000
    rots = rand_rotations(NROT, rng)
    t0 = time.time()
    # rotated-map null, vectorised per ligand
    from scipy.interpolate import RegularGridInterpolator
    res = {}
    lig_ids = list(P_.keys())
    nl = len(lig_ids)
    null_pct = np.zeros((NROT, nl))
    for li, lid in enumerate(lig_ids):
        rw, rl, nstruct = M.maps(lid)
        fw, fl = M.interp(rw), M.interp(rl)
        ent = P_[lid]
        sets = [ent["crystal"]] + ent["poses"]
        rec = {"nstruct": nstruct, "W": [], "Wrew": [], "Wpen": [], "Wocc": []}
        for xyz, el in sets:
            w, rew, pen = w_score(fw(xyz), el)
            rec["W"].append(w); rec["Wrew"].append(rew); rec["Wpen"].append(pen)
            rec["Wocc"].append(float(fl(xyz).mean()))
        for k in ("W", "Wrew", "Wpen", "Wocc"):
            rec[k] = np.array(rec[k])
        # null: evaluate every pose with the map rotated by each R (batch over rotations)
        Wrot = np.zeros((NROT, len(sets)))
        for j, (xyz, el) in enumerate(sets):
            rel = xyz - M.fe0                                    # (n,3)
            # map rotated by R: rho_R(x) = rho(R^T (x-Fe) + Fe); R^T rel = rel @ R
            q = np.einsum("ak,rkm->ram", rel, rots) + M.fe0      # (NROT, n, 3)
            vals = fw(q.reshape(-1, 3)).reshape(NROT, -1)
            e = np.array([x.upper() for x in el])
            no = np.isin(e, ["N", "O"]); c = e == "C"
            Wrot[:, j] = (vals[:, no].sum(1) - vals[:, c].sum(1)) / len(e)
        rec["Wrot"] = Wrot
        res[lid] = rec
        null_pct[:, li] = [pct_rank(Wrot[r, 0], Wrot[r, 1:]) for r in range(NROT)]
        if li % 10 == 0:
            print(f"g1 {li}/{nl} {time.time()-t0:.0f}s", flush=True)

    def stat(key):
        return np.array([pct_rank(res[l][key][0], res[l][key][1:]) for l in lig_ids])

    out = {"n_ligands": nl, "nstruct_range": [int(min(r["nstruct"] for r in res.values())),
                                              int(max(r["nstruct"] for r in res.values()))]}
    for key in ("W", "Wrew", "Wpen", "Wocc"):
        pc = stat(key)
        try:
            p = float(wilcoxon(pc - 0.5, alternative="greater").pvalue)
        except Exception:
            p = float("nan")
        out[key] = {"median_pct": float(np.median(pc)), "mean_pct": float(pc.mean()),
                    "ci_median": boot_ci(pc, np.median), "wilcoxon_p": p}
    # rotated-map null for W
    null_med = np.median(null_pct, axis=1)
    out["W"]["null_median_p99"] = float(np.percentile(null_med, 99))
    out["W"]["null_median_mean"] = float(null_med.mean())
    out["W"]["null_exceed_frac"] = float((null_med >= out["W"]["median_pct"]).mean())
    # rotated null of the (median) statistic for occupancy: same rotation on the occupancy map
    # (computed below)
    # W with occupancy regressed out: within-ligand OLS residual of W on Wocc over the 21 candidates
    resid_pct = []
    for l in lig_ids:
        w, o = res[l]["W"], res[l]["Wocc"]
        A = np.c_[np.ones_like(o), o]
        beta, *_ = np.linalg.lstsq(A, w, rcond=None)
        r = w - A @ beta
        resid_pct.append(pct_rank(r[0], r[1:]))
    resid_pct = np.array(resid_pct)
    try:
        pr = float(wilcoxon(resid_pct - 0.5, alternative="greater").pvalue)
    except Exception:
        pr = float("nan")
    out["W_resid_on_occ"] = {"median_pct": float(np.median(resid_pct)), "ci_median": boot_ci(resid_pct, np.median),
                             "wilcoxon_p": pr}
    # partial rank correlation of W with truth (crystal = 1.0 LDDT-PLI) given Wocc, within-ligand ranks
    def partial(lig_idx):
        rw_, ro_, ry_ = [], [], []
        for i in lig_idx:
            l = lig_ids[i]
            y = np.r_[1.0, P_[l]["lddt"]]
            rw_.append(rankdata(res[l]["W"])); ro_.append(rankdata(res[l]["Wocc"])); ry_.append(rankdata(y))
        a, b, c = (np.concatenate(x) for x in (rw_, ro_, ry_))
        def r(x, y): return np.corrcoef(x, y)[0, 1]
        rab, rac, rbc = r(a, c), r(b, c), r(a, b)
        return (rab - rac * rbc) / np.sqrt(max((1 - rac ** 2) * (1 - rbc ** 2), 1e-12))
    pt = partial(range(nl))
    rb = np.random.default_rng(7)
    boots = [partial(rb.integers(0, nl, nl)) for _ in range(1000)]
    out["partial_rank_corr_W_truth_given_occ"] = {"value": float(pt), "ci": [float(np.percentile(boots, 2.5)),
                                                                              float(np.percentile(boots, 97.5))]}
    # G1 decision under the frozen rule
    w = out["W"]
    out["G1_median_ok"] = w["median_pct"] >= 0.70
    out["G1_wilcoxon_ok"] = w["wilcoxon_p"] < 0.01
    out["G1_null_ok"] = w["median_pct"] > w["null_median_p99"]
    pc_ = out["partial_rank_corr_W_truth_given_occ"]
    out["G1_partial_ok"] = pc_["value"] > 0 and pc_["ci"][0] > 0
    out["G1_pass"] = bool(out["G1_median_ok"] and out["G1_wilcoxon_ok"] and out["G1_null_ok"] and out["G1_partial_ok"])
    json.dump(out, open(OUT / "g1.json", "w"), indent=1, default=float)
    rows = []
    for l in lig_ids:
        rows.append({"ligand": l, "nstruct": res[l]["nstruct"], "pct_W": pct_rank(res[l]["W"][0], res[l]["W"][1:]),
                     "pct_Wocc": pct_rank(res[l]["Wocc"][0], res[l]["Wocc"][1:]),
                     "W_crystal": res[l]["W"][0], "W_pose_mean": res[l]["W"][1:].mean(),
                     "n_atoms": len(P_[l]["crystal"][1])})
    pd.DataFrame(rows).to_csv(OUT / "g1_per_ligand.csv", index=False)
    pickle.dump({l: {k: v for k, v in res[l].items() if k != "Wrot"} for l in lig_ids}, open(OUT / "scores.pkl", "wb"))
    np.save(OUT / "null_median_pct.npy", null_med)
    print(json.dumps(out, indent=1, default=float))
    return out


def g2():
    import pickle
    g1j = json.load(open(OUT / "g1.json"))
    if not g1j["G1_pass"]:
        print("G1 failed; G2 not run"); return
    raise SystemExit("G2 requested but implementation only runs when G1 passes; see FINDING 049")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("stage", choices=["build", "poses", "g1", "g2", "all"])
    a = ap.parse_args()
    if a.stage in ("build", "all"): build()
    if a.stage in ("poses", "all"): poses()
    if a.stage in ("g1", "all"):
        o = g1()
    if a.stage == "g2": g2()
