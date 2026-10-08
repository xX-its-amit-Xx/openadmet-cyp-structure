"""Grid cavity detection in the heme frame (probe-accessible, buriedness by ray casting)."""
import numpy as np
from scipy.spatial import cKDTree
from scipy import ndimage

VDW = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "FE": 1.40, "F": 1.47, "CL": 1.75, "P": 1.80}
PROBE = 1.4
SP = 0.75
BOX = dict(x=(-24, 24), y=(-24, 24), z=(-9, 30))


def fib(n):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * i / n); th = np.pi * (1 + 5 ** 0.5) * i
    return np.stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)], 1)

RAYS = fib(24)


def grid():
    ax = [np.arange(BOX[k][0], BOX[k][1] + 1e-6, SP) for k in "xyz"]
    G = np.stack(np.meshgrid(*ax, indexing="ij"), -1)
    return ax, G


def atoms_arrays(r):
    xyz = list(r["prot_f"]); el = [m[3].upper() for m in r["prot_meta"]]
    xyz += list(r["heme_f"]); el += [e.upper() for e in r["heme_elem"]]
    xyz = np.asarray(xyz); rad = np.array([VDW.get(e, 1.7) for e in el])
    return xyz, rad


def cavity(r, buried_frac=0.70, maxray=14.0, step=1.5, ligand_xyz=None, seed=(0, 0, 4.0), groove_center=None, groove_r=7.0, groove_frac=0.40):
    """Returns dict(points (N,3) probe-center cavity pts of the component containing the seed,
    ses points (M,3) = SES-like cavity volume points). Optional ligand_xyz are NOT obstacles."""
    xyz, rad = atoms_arrays(r)
    tree = cKDTree(xyz)
    ax, G = grid(); shp = G.shape[:-1]; P = G.reshape(-1, 3)
    # nearest atom surface distance (use pair query with k=6 for radii variation)
    dd, ii = tree.query(P, k=8, distance_upper_bound=6.0)
    ii2 = np.where(np.isfinite(dd), ii, 0)
    surf = np.where(np.isfinite(dd), dd - rad[ii2], 99.0).min(1)
    acc = surf >= PROBE
    idx = np.where(acc)[0]
    # buriedness
    Q = P[idx]
    hits = np.zeros(len(idx), int)
    for d in RAYS:
        hit = np.zeros(len(idx), bool)
        for s in np.arange(step, maxray + 1e-6, step):
            pts = Q + d * s
            dd2, jj = tree.query(pts, k=1, distance_upper_bound=3.0)
            h = np.isfinite(dd2) & (dd2 < rad[np.where(np.isfinite(dd2), jj, 0)] + 0.2)
            hit |= h
        hits += hit
    groove = None
    if groove_center is not None:
        gm = np.linalg.norm(Q - np.array(groove_center), axis=1) <= groove_r
        gm &= hits >= groove_frac * len(RAYS)
        groove = Q[gm]
    buried = np.zeros(len(P), bool); buried[idx[hits >= buried_frac * len(RAYS)]] = True
    B = buried.reshape(shp)
    lab, n = ndimage.label(B, structure=np.ones((3, 3, 3)))
    # seed component: nearest buried point to seed
    bp = np.argwhere(B)
    if len(bp) == 0: return None
    cpos = np.stack([ax[0][bp[:, 0]], ax[1][bp[:, 1]], ax[2][bp[:, 2]]], 1)
    k = np.argmin(np.linalg.norm(cpos - np.array(seed), axis=1))
    if np.linalg.norm(cpos[k] - np.array(seed)) > 4.0:
        return dict(points=np.zeros((0, 3)), ses=np.zeros((0, 3)), groove=groove, seed_gap=float(np.linalg.norm(cpos[k] - np.array(seed))))
    L = lab[tuple(bp[k])]
    comp = lab == L
    cp = np.stack(np.nonzero(comp), 1)
    pts = np.stack([ax[0][cp[:, 0]], ax[1][cp[:, 1]], ax[2][cp[:, 2]]], 1)
    # SES-like: any grid point outside vdW within probe radius of a component centre
    ctree = cKDTree(pts)
    dcomp, _ = ctree.query(P, distance_upper_bound=PROBE)
    ses_mask = np.isfinite(dcomp) & (surf >= 0.0)
    return dict(points=pts, ses=P[ses_mask], groove=groove, seed_gap=float(np.linalg.norm(cpos[k] - np.array(seed))))
