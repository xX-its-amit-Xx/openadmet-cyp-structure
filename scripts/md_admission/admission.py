"""PREREG_md_pocket_admission.md: does an MD pocket (apo, 3x100 ns) admit the crystal pose of 87 ligands it never saw?
usage (Explorer, CPU job): admission.py <runs_root> <inputs.npz> <outdir> [stride_frames=25]   (frames are 20 ps -> 25 = 500 ps)
Per rep x ligand: P(admit | crystal pose) over frames, P(admit | random rotation about the centroid) (200 rotations, seed 20261011), static apo."""
import sys, os, glob, json, numpy as np, mdtraj as md
from scipy.spatial import cKDTree
from multiprocessing import Pool
runs_root, INP, OUT = sys.argv[1], sys.argv[2], sys.argv[3]; STRIDE = int(sys.argv[4]) if len(sys.argv) > 4 else 25
BUILD = os.path.join(runs_root, "build"); os.makedirs(OUT, exist_ok=True)
RESMAP = json.load(open(os.path.join(BUILD, "res_map.json"))); _Z = np.load(INP, allow_pickle=True); Z = {k: _Z[k] for k in _Z.files}
LIGS = sorted({k.split("__")[0] for k in Z}); CUT = 2.2; NROT = 200
def kabsch_apply(P, Q, X):
    pc, qc = P.mean(0), Q.mean(0); H = (P - pc).T @ (Q - qc); U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T)); R = Vt.T @ np.diag([1, 1, d]) @ U.T; return (X - pc) @ R.T + qc
def unwrap(t):
    top = t.topology; V = t.unitcell_vectors
    sh = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], float); cand = np.einsum("sk,fkd->fsd", sh, V)
    ca = {r.index: [a.index for a in r.atoms if a.name == "CA"][0] for r in top.residues if r.name != "HEM"}
    sg = [a.index for a in top.atoms if a.residue.name == "CYM" and a.name == "SG"][0]; fe = [a.index for a in top.atoms if a.residue.name == "HEM" and a.name == "FE"][0]; prev = None
    for r in top.residues:
        idx = np.array([a.index for a in r.atoms]); ref_i = fe if r.name == "HEM" else ca[r.index]; anchor = sg if r.name == "HEM" else prev
        if anchor is not None:
            d = t.xyz[:, ref_i, :][:, None, :] + cand - t.xyz[:, anchor, :][:, None, :]; best = np.argmin(np.linalg.norm(d, axis=2), axis=1)
            t.xyz[:, idx, :] += cand[np.arange(t.n_frames), best][:, None, :]
        if r.name != "HEM": prev = ca[r.index]
def rotations(n, seed):
    rng = np.random.default_rng(seed); q = rng.normal(size=(n, 4)); q /= np.linalg.norm(q, axis=1, keepdims=True)
    w, x, y, z = q.T
    return np.stack([np.stack([1-2*(y*y+z*z), 2*(x*y-z*w), 2*(x*z+y*w)], 1), np.stack([2*(x*y+z*w), 1-2*(x*x+z*z), 2*(y*z-x*w)], 1), np.stack([2*(x*z-y*w), 2*(y*z+x*w), 1-2*(x*x+y*y)], 1)], 1)
ROT = rotations(NROT, 20261011)
def prep_frame_atoms(xyz_A, top, resnum):
    keep = [a.index for a in top.atoms if a.residue.name != "HEM" and a.element.symbol != "H" and a.residue.name not in ("HOH", "WAT")]
    ca = {resnum[a.residue.index]: a.index for a in top.atoms if a.name == "CA" and a.residue.name != "HEM"}
    return keep, ca
def score_frame(args):
    X, keep, ca = args; res = []
    for L in LIGS:
        cca = Z[f"{L}__ca"]; common = [(int(r[0]), r[1:]) for r in cca if int(r[0]) in ca]
        if len(common) < 100: res.append((L, np.nan, np.nan)); continue
        P_ = np.array([X[ca[r]] for r, _ in common]); Q_ = np.array([c for _, c in common])
        Xa = kabsch_apply(P_, Q_, X[keep]); tree = cKDTree(Xa)
        lig = Z[f"{L}__lig"]; d0 = tree.query(lig)[0].min()
        cen = lig.mean(0); rl = np.einsum("rij,aj->rai", ROT, lig - cen) + cen
        dr = tree.query(rl.reshape(-1, 3))[0].reshape(NROT, -1).min(1)
        res.append((L, float(d0), float((dr >= CUT).mean())))
    return res
if __name__ == "__main__":
    rows = []
    t0 = md.load(f"{BUILD}/solute.pdb"); top0 = t0.topology; rm = RESMAP
    resnum0 = {r.index: (rm[i] if i < len(rm) else -1) for i, r in enumerate(top0.residues)}
    # static apo = the solute start structure
    keep, ca = prep_frame_atoms(None, top0, resnum0)
    static = score_frame((t0.xyz[0] * 10.0, keep, ca))
    for L, d0, pr in static: rows.append(dict(rep="static_apo", frame=0, ligand=L, min_contact=d0, rot_admit=pr))
    for rep in ("apo_rep1", "apo_rep2", "apo_rep3"):
        rd = f"{runs_root}/{rep}"; ncs = [d.replace(".done", ".nc") for d in sorted(glob.glob(f"{rd}/seg_*.done"))]
        t = md.load(ncs, top=f"{BUILD}/solute.pdb"); unwrap(t); t = t[int(2000 / 20)::STRIDE]   # skip first 2 ns
        keep, ca = prep_frame_atoms(None, t.topology, resnum0); print(rep, t.n_frames, "frames", flush=True)
        with Pool(int(os.environ.get("NPROC", "8"))) as p:
            out = p.map(score_frame, [(t.xyz[f] * 10.0, keep, ca) for f in range(t.n_frames)], chunksize=4)
        for f, o in enumerate(out):
            for L, d0, pr in o: rows.append(dict(rep=rep, frame=f, ligand=L, min_contact=d0, rot_admit=pr))
    import pandas as pd; pd.DataFrame(rows).to_csv(f"{OUT}/admission_frames.csv", index=False); print("done", len(rows))
