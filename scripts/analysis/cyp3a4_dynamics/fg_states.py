#!/usr/bin/env python
"""Does apo MD reach the crystal 'alt' F/G (205-225) / G-helix (226-250) conformations?
Crystal states = average-linkage clusters (1.5 A) of holo+apo chains with the segment fully resolved (Stage-1 ensemble).
usage: fg_states.py <runs_root> <stage1_dir> <outdir> rep1=apo_rep1,rep2=apo_rep2,rep3=apo_rep3"""
import sys, os, json, glob
import numpy as np, pandas as pd, mdtraj as md
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform
runs, S1, OUT, reps = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), os.path.abspath(sys.argv[3]), sys.argv[4].split(",")
os.makedirs(OUT, exist_ok=True)
E = np.load(f"{S1}/ensemble_aligned_ca.npz", allow_pickle=True)
keys = list(E["keys"]); res = list(E["res_ext"]); X = E["X_ext"].astype(float)
core_res = list(E["core"]); core_xyz = E["core_xyz"].astype(float)
RESMAP = json.load(open(f"{runs}/build/res_map.json"))
REG = {"FG_205_225": (205, 225), "G_226_250": (226, 250), "BC_98_125": (98, 125)}
states = {}
for name, (lo, hi) in REG.items():
    ids = [res.index(r) for r in range(lo, hi + 1) if r in res]
    C = X[:, ids]; ok = np.where(~np.isnan(C).any((1, 2)))[0]
    D = np.sqrt(((C[ok][:, None] - C[ok][None]) ** 2).sum(-1).mean(-1))
    lab = fcluster(linkage(squareform(D, checks=False), "average"), 1.5, "distance")
    order = sorted(set(lab), key=lambda k: -(lab == k).sum())
    i_apo = list(ok).index(keys.index("1TQN_A")); k_apo = lab[i_apo]
    big = [k for k in order if (lab == k).sum() >= 8]
    st = {}
    for k in big:
        mem = ok[lab == k]
        st["apo-like(1TQN)" if k == k_apo else f"alt{len(st)}"] = dict(members=[keys[m] for m in mem], coords=C[mem], ids=ids)
    states[name] = st
    print(name, {k: len(v["members"]) for k, v in st.items()}, flush=True)
json.dump({n: {k: v["members"] for k, v in st.items()} for n, st in states.items()}, open(f"{OUT}/crystal_fg_states_members.json", "w"))

def kabsch_apply(P, Q, Xf):
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc); U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T)); R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return (Xf - pc) @ R.T + qc

def unwrap(t):
    top = t.topology; V = t.unitcell_vectors
    sh = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], float)
    cand = np.einsum("sk,fkd->fsd", sh, V)
    ca = {r.index: [a.index for a in r.atoms if a.name == "CA"][0] for r in top.residues if r.name != "HEM"}
    prev = None
    for r in top.residues:
        if r.name == "HEM": continue
        idx = np.array([a.index for a in r.atoms])
        if prev is not None:
            d = t.xyz[:, ca[r.index], :][:, None, :] + cand - t.xyz[:, prev, :][:, None, :]
            best = np.argmin(np.linalg.norm(d, axis=2), axis=1)
            t.xyz[:, idx, :] += cand[np.arange(t.n_frames), best][:, None, :]
        prev = ca[r.index]

rows = []; summ = {}
for spec in reps:
    label, rd = spec.split("=")
    t = md.load([f.replace(".done", ".nc") for f in sorted(glob.glob(f"{runs}/{rd}/seg_*.done"))], top=f"{runs}/build/solute.pdb")
    unwrap(t)
    top = t.topology
    resnum = {r.index: RESMAP[r.index] for r in top.residues}
    ca = {resnum[a.residue.index]: a.index for a in top.atoms if a.name == "CA" and a.residue.name != "HEM"}
    cidx = [ca[r] for r in core_res if r in ca]; cref = np.array([core_xyz[core_res.index(r)] for r in core_res if r in ca]) / 10.0
    for f in range(t.n_frames): t.xyz[f] = kabsch_apply(t.xyz[f][cidx], cref, t.xyz[f])
    out = {"time_ns": (np.arange(t.n_frames) + 1) * 0.02}
    for name, (lo, hi) in REG.items():
        rr = [r for r in range(lo, hi + 1) if r in res]
        F = t.xyz[:, [ca[r] for r in rr]] * 10
        for sname, st in states[name].items():
            Cs = st["coords"]                       # members x n x 3
            d = np.sqrt(((F[:, None] - Cs[None]) ** 2).sum(-1).mean(-1))   # frames x members
            out[f"{name}_{sname}_nearest"] = d.min(1)
            meanc = Cs.mean(0); out[f"{name}_{sname}_tomean"] = np.sqrt(((F - meanc[None]) ** 2).sum(-1).mean(-1))
    df = pd.DataFrame(out); df.insert(0, "replica", label); rows.append(df)
    s = {}
    for name in REG:
        for sname in states[name]:
            v = df[f"{name}_{sname}_nearest"].values[100:]
            s[f"{name}_{sname}"] = dict(n_crystal_members=len(states[name][sname]["members"]), min_rmsd=float(v.min()), p5=float(np.percentile(v, 5)),
                                       median=float(np.median(v)), frac_within_1p5A=float((v < 1.5).mean()), frac_within_1p0A=float((v < 1.0).mean()))
        a = df[f"{name}_apo-like(1TQN)_nearest"].values[100:]
        alts = [df[f"{name}_{k}_nearest"].values[100:] for k in states[name] if k != "apo-like(1TQN)"]
        if alts:
            amin = np.min(alts, axis=0)
            s[f"{name}_closer_to_alt_than_apo_like"] = float((amin < a).mean())
    summ[label] = s
    print(label, "done", flush=True)
pd.concat(rows).to_csv(f"{OUT}/fg_state_timeseries.csv.gz", index=False, float_format="%.3f")
json.dump(summ, open(f"{OUT}/fg_state_summary.json", "w"), indent=1)
print("FG STATES DONE")
