"""Index construction + scoring library (runs on Explorer).  See PREREG_pdb_interaction_prior.md.

Density per (residue type r, rotamer bin b, ligand class k): weighted record histogram on a 0.5 A grid, +-8 A (32^3),
gaussian-smoothed with sigma = 0.5 A (1 voxel).  Shrinkage to the all-residue density of class k with pseudocount ALPHA:
    p_rbk(v) = (C_rbk(v) + ALPHA * Bn_k(v)) / (N_rbk + ALPHA),  Bn_k = sum_rb C_rbk / sum_rb N_rbk
    term(r,b,k,v) = max(log(p_rbk(v) / Bn_k(v)), FLOOR);  Bn_k(v) == 0 or outside the box -> FLOOR (no precedent).
Pose score S = mean over ligand atoms (that contact >= 1 residue) of the mean term over that atom's contacted residues.
"""
import sys, glob
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter
sys.path.insert(0, str(Path(__file__).parent))
from common import *

NB = 9
NCELL = NAA * NB * NC
NVOX = NG ** 3


def load_records(W):
    """concat shards -> dict of arrays with GLOBAL site ids + site table (DataFrame)."""
    fs = sorted(glob.glob(str(Path(W) / "records" / "shard_*.npz")))
    cols = ["site", "r", "b", "k", "xyz", "rs_site", "rs_r", "rs_b"]
    acc = {c: [] for c in cols}
    sites, off = [], 0
    for f in fs:
        z = np.load(f)
        n = len(z["site_pdb"])
        for c in cols:
            a = z[c]
            if c in ("site", "rs_site"):
                a = a + off
            acc[c].append(a)
        sites.append(pd.DataFrame({"pdb": z["site_pdb"], "code": z["site_code"], "chain": z["site_chain"],
                                   "lchain": z["site_lchain"], "lres": z["site_lres"], "year": z["site_year"],
                                   "resn": z["site_resn"], "nat": z["site_nat"]}))
        off += n
    rec = {c: np.concatenate(acc[c]) for c in cols}
    st = pd.concat(sites, ignore_index=True)
    return rec, st


def attach_flags(st, W):
    """fam flags (entry level) and 30%-identity cluster weights (1 / #sites in cluster)."""
    ef = pd.read_parquet(Path(W) / "entry_flags.parquet")
    cc = pd.read_parquet(Path(W) / "chain_cluster.parquet")
    cc["pdb"] = cc.pdb.str.lower()
    st = st.merge(ef, on="pdb", how="left").merge(cc, left_on=["pdb", "chain"], right_on=["pdb", "chain"], how="left")
    st["fam_p450"] = st.fam_p450.fillna(False).astype(bool); st["fam_nr"] = st.fam_nr.fillna(False).astype(bool)
    st["cluster"] = st.cluster.fillna(st.pdb + "_" + st.chain)
    n = st.groupby("cluster")["pdb"].transform("size")
    st["w"] = 1.0 / n
    return st


def vox(xyz):
    """float16/32 local coords -> flat voxel index (0..NVOX-1); caller guarantees |x|<HALF."""
    i = np.floor((xyz.astype(np.float32) + HALF) / GRID).astype(np.int64)
    i = np.clip(i, 0, NG - 1)
    return (i[:, 0] * NG + i[:, 1]) * NG + i[:, 2]


def build_T(rec, st_w, site_mask):
    """Return T (float32, shape (NAA,NB,NC,NG,NG,NG)), N (NAA,NB,NC) weighted counts, from sites where site_mask."""
    keep = site_mask[rec["site"]]
    cell = (rec["r"][keep].astype(np.int64) * NB + rec["b"][keep]) * NC + rec["k"][keep]
    flat = cell * NVOX + vox(rec["xyz"][keep])
    w = st_w[rec["site"][keep]].astype(np.float64)
    C = np.bincount(flat, weights=w, minlength=NCELL * NVOX).astype(np.float32).reshape(NCELL, NG, NG, NG)
    N = np.bincount(cell, weights=w, minlength=NCELL).astype(np.float64)
    C = gaussian_filter(C, sigma=(0, 1, 1, 1), mode="constant")          # sigma = 0.5 A = 1 voxel
    C = C.reshape(NAA, NB, NC, NVOX)
    N = N.reshape(NAA, NB, NC)
    Bsum = C.sum((0, 1)).astype(np.float64)                              # (NC, NVOX)
    Bn = (Bsum / np.maximum(N.sum((0, 1))[:, None], 1e-12)).astype(np.float32)
    T = np.empty(C.shape, np.float32)
    for r in range(NAA):
        p = (C[r] + ALPHA * Bn[None]) / (N[r][..., None].astype(np.float32) + ALPHA)
        with np.errstate(divide="ignore", invalid="ignore"):
            t = np.log(p / Bn[None])
        t[:, Bn == 0] = FLOOR if False else FLOOR
        t = np.where(np.isfinite(t), t, FLOOR)
        T[r] = np.maximum(t, FLOOR)
    return T, N


def pose_scores(T, pose, A, Rt, Rb, K, L, rt_map=None):
    """vectorised score for a table of pair records belonging to many poses.
    `pose` is a unique int id per pose (global). Returns dict pose_id -> score (array aligned to np.unique(pose))."""
    inb = np.all(np.abs(L) < HALF, axis=1)
    idx = np.zeros(len(L), np.int64)
    idx[inb] = vox(L[inb])
    rt = Rt if rt_map is None else rt_map[Rt]
    val = np.full(len(L), FLOOR, np.float32)
    tf = T.reshape(NAA * NB * NC, NVOX)
    cell = (rt.astype(np.int64) * NB + Rb) * NC + K
    val[inb] = tf[cell[inb], idx[inb]]
    # per (pose, atom) mean, then per pose mean over atoms with >= 1 pair
    up, pinv = np.unique(pose, return_inverse=True)
    key = pinv.astype(np.int64) * 4096 + A.astype(np.int64)
    uk, kinv = np.unique(key, return_inverse=True)
    s = np.bincount(kinv, weights=val); c = np.bincount(kinv)
    atom_mean = s / c
    pk = uk // 4096
    ps = np.bincount(pk, weights=atom_mean, minlength=len(up)); pc = np.bincount(pk, minlength=len(up))
    out = np.where(pc > 0, ps / np.maximum(pc, 1), FLOOR)
    return up, out


def pct(sc_cry, sc_dec):
    sc_dec = np.asarray(sc_dec)
    return float(((sc_dec < sc_cry).sum() + 0.5 * (sc_dec == sc_cry).sum()) / len(sc_dec))
