#!/usr/bin/env python
"""Analyse apo CYP3A4 MD replicas against the crystal ensemble (Stage-1 outputs).

usage: analyze_md.py <runs_root> <stage1_dir> <outdir> <label=rep1,rep2,...> [stride_ps=100] [skip_ns=2]
Runs on Explorer inside a Slurm CPU job (fpocket on every stride_ps frame).
"""
import sys, os, json, glob, re, subprocess, shutil, math, tempfile
import numpy as np, pandas as pd, mdtraj as md
from multiprocessing import Pool
runs_root, S1, OUT, reps = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4].split(",")
BUILD = os.path.join(runs_root, "build")
RESMAP = json.load(open(os.path.join(BUILD, "res_map.json")))   # original (1TQN) residue number per solute residue, file order
STRIDE_PS = float(sys.argv[5]) if len(sys.argv) > 5 else 100.0
SKIP_NS = float(sys.argv[6]) if len(sys.argv) > 6 else 2.0
OUT = os.path.abspath(OUT); S1 = os.path.abspath(S1); runs_root = os.path.abspath(runs_root)
os.makedirs(OUT, exist_ok=True)
TMP = os.path.join(OUT, "tmp_frames"); os.makedirs(TMP, exist_ok=True)
SINGLED = [215, 212, 304, 210, 108, 119, 106]
CHI = {"ARG": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD")], "PHE": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
       "LEU": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")], "SER": [("N", "CA", "CB", "OG")]}
FOLD2 = {"PHE"}
RING = ("NA", "NB", "NC", "ND", "C1A", "C2A", "C3A", "C4A", "C1B", "C2B", "C3B", "C4B", "C1C", "C2C", "C3C", "C4C",
        "C1D", "C2D", "C3D", "C4D", "CHA", "CHB", "CHC", "CHD")

def wrap(a): return (a + 180.0) % 360.0 - 180.0
def adist(a, b, per): return np.abs(((a - b + per / 2.0) % per) - per / 2.0)   # per = 360, or 180 for the PHE/TYR/ASP ring-flip chi2

E = np.load(f"{S1}/ensemble_aligned_ca.npz", allow_pickle=True)
core_res = list(E["core"]); core_xyz = E["core_xyz"].astype(float)
ens_res = list(E["res_ext"]); ensX = E["X_ext"].astype(float); ens_keys = list(E["keys"]); ens_apo = E["apo"]
crystal_vol = pd.read_csv(f"{S1}/crystal_active_site_pocket.csv")
holo_states = json.load(open(f"{S1}/singled_residue_holo_states.json"))
cl_cryst = pd.read_csv(f"{S1}/pocket_clusters_all.csv")

def kabsch_apply(P, Q, X):
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc); U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T)); R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return (X - pc) @ R.T + qc

def unwrap_by_residue_chain(t):
    """Make the solute whole by placing every residue at the periodic image nearest its sequence predecessor (CA to CA),
    and the heme nearest Cys442 SG.  Needed because AMBER wraps per MOLECULE and the 282-285 gap (plus the unbonded heme)
    splits the solute into 3 molecules; mdtraj image_molecules left rep2 with residues in a different image for some frames."""
    top = t.topology
    V = t.unitcell_vectors                                   # frames x 3 x 3 (nm)
    sh = np.array([[i, j, k] for i in (-1, 0, 1) for j in (-1, 0, 1) for k in (-1, 0, 1)], float)   # 27 x 3
    cand = np.einsum("sk,fkd->fsd", sh, V)                    # frames x 27 x 3
    res = list(top.residues)
    ca = {}
    for r in res:
        if r.name == "HEM": continue
        ca[r.index] = [a.index for a in r.atoms if a.name == "CA"][0]
    sg = [a.index for a in top.atoms if a.residue.name == "CYM" and a.name == "SG"][0]
    fe = [a.index for a in top.atoms if a.residue.name == "HEM" and a.name == "FE"][0]
    prev = None
    for r in res:
        idx = np.array([a.index for a in r.atoms])
        ref_i = fe if r.name == "HEM" else ca[r.index]
        anchor = sg if r.name == "HEM" else prev
        if anchor is not None:
            d = t.xyz[:, ref_i, :][:, None, :] + cand - t.xyz[:, anchor, :][:, None, :]
            best = np.argmin(np.linalg.norm(d, axis=2), axis=1)
            t.xyz[:, idx, :] += cand[np.arange(t.n_frames), best][:, None, :]
        if r.name != "HEM": prev = ca[r.index]

def load_rep(rd):
    done = sorted(glob.glob(f"{rd}/seg_*.done"))
    ncs = [d.replace(".done", ".nc") for d in done]
    return md.load(ncs, top=f"{BUILD}/solute.pdb")

def analyse_rep(label, rd):
    t = load_rep(rd)
    top = t.topology
    resnum = {r.index: RESMAP[r.index] for r in top.residues}
    assert [r.name for r in top.residues if resnum[r.index] == 442] == ["CYM"]
    byname = {}
    for r in top.residues:
        byname[resnum[r.index]] = r
    prot_atoms = [a.index for a in top.atoms if a.residue.name != "HEM"]
    unwrap_by_residue_chain(t)
    ca = {resnum[a.residue.index]: a.index for a in top.atoms if a.name == "CA" and a.residue.name != "HEM"}
    core_idx = [ca[r] for r in core_res if r in ca]
    core_ref = np.array([core_xyz[core_res.index(r)] for r in core_res if r in ca]) / 10.0
    # per-frame Kabsch fit to the mean crystal core frame (Angstrom -> nm)
    X = t.xyz.copy()
    for f in range(t.n_frames):
        X[f] = kabsch_apply(X[f][core_idx], core_ref, X[f])
    t.xyz = X
    dt_ps = 20.0
    nskip = int(SKIP_NS * 1000 / dt_ps)
    time_ns = (np.arange(t.n_frames) + 1) * dt_ps / 1000.0
    out = dict(label=label, n_frames=t.n_frames, length_ns=float(time_ns[-1]), skip_ns=SKIP_NS)
    # heme restraint sanity
    sg = [a.index for a in top.atoms if a.residue.name == "CYM" and a.name == "SG"][0]
    fe = [a.index for a in top.atoms if a.residue.name == "HEM" and a.name == "FE"][0]
    dfes = np.linalg.norm(t.xyz[:, fe] - t.xyz[:, sg], axis=1) * 10
    out["Fe_SG_A_mean_sd"] = [float(dfes.mean()), float(dfes.std())]
    # ---- chi angles
    ts = {"time_ns": time_ns}
    rows = []
    for rn in SINGLED:
        r = byname[rn]; nm = r.name
        atoms = {a.name: a.index for a in r.atoms}
        chis = []
        for q in CHI.get(nm, []):
            ang = np.degrees(md.compute_dihedrals(t, [[atoms[x] for x in q]]))[:, 0]
            chis.append(ang)
        if nm in FOLD2 and len(chis) > 1:
            chis[1] = ((chis[1] + 90.0) % 180.0) - 90.0
        for k, a in enumerate(chis):
            ts[f"R{rn}_chi{k+1}"] = a
        per = np.array([360.0, 180.0 if nm in FOLD2 else 360.0][: len(chis)])
        hs = holo_states[str(rn)]
        apo = np.array([np.nan if v is None else v for v in hs["apo"]])[: len(chis)]
        cur = np.stack(chis, 1)
        def near(vec):
            dd = adist(cur, vec[None, :], per)
            dd = np.where(np.isnan(vec)[None, :], 0, dd)
            return dd.max(1) <= 30.0
        novel = []
        for key, c1, c2 in hs["holo"]:
            v = np.array([np.nan if c1 is None else c1, np.nan if c2 is None else c2])[: len(chis)]
            if np.all(np.isnan(v)): continue
            dd = adist(v, apo, per); dd = np.where(np.isnan(v) | np.isnan(apo), 0, dd)
            if dd.max() > 30: novel.append((key, v))
        in_apo = near(apo)
        in_nov = np.zeros(t.n_frames, bool); which = np.zeros(t.n_frames, int)
        per_key = {}
        for key, v in novel:
            m = near(v); per_key[key] = m
            in_nov |= m
        # any-holo
        in_any = in_apo.copy()
        for key, c1, c2 in hs["holo"]:
            v = np.array([np.nan if c1 is None else c1, np.nan if c2 is None else c2])[: len(chis)]
            if not np.all(np.isnan(v)): in_any |= near(v)
        sl = slice(nskip, None)
        half = (t.n_frames + nskip) // 2
        # --- calibrated (POST-HOC, added after a 15-ns smoke test showed the pre-registered metric is near-vacuous) ---
        rng = np.random.default_rng(0)
        rnd = rng.uniform(-180, 180, size=(20000, len(chis)))
        if nm in FOLD2 and len(chis) > 1: rnd[:, 1] = rng.uniform(-90, 90, size=20000)
        null_hit = np.zeros(20000, bool)
        for key, v in novel:
            dd = adist(rnd, v[None, :], per); dd = np.where(np.isnan(v)[None, :], 0, dd)
            null_hit |= dd.max(1) <= 30.0
        null_frac = float(null_hit.mean())
        notapo = ~in_apo[sl]
        edges = np.diff(np.concatenate([[0], notapo.astype(int), [0]]))
        starts, ends = np.where(edges == 1)[0], np.where(edges == -1)[0]
        n_events = int(((ends - starts) >= 5).sum())
        # holo state census (greedy 30-deg clustering of ALL holo chain vectors)
        cen = []
        for key, c1, c2 in hs["holo"]:
            v = np.array([np.nan if c1 is None else c1, np.nan if c2 is None else c2])[: len(chis)]
            if np.all(np.isnan(v)): continue
            for c in cen:
                dd = adist(v, c["v"], per); dd = np.where(np.isnan(v) | np.isnan(c["v"]), 0, dd)
                if dd.max() <= 30: c["n"] += 1; break
            else: cen.append(dict(v=v, n=1))
        cen.sort(key=lambda c: -c["n"]); ntot = sum(c["n"] for c in cen)
        parts = []
        for c in cen[:4]:
            m = near(c["v"])[sl].mean()
            da = adist(c["v"], apo, per); da = np.where(np.isnan(c["v"]) | np.isnan(apo), 0, da)
            parts.append("(%s|holo %.2f|MD %.2f|%s)" % (",".join("%.0f" % x for x in c["v"]), c["n"] / ntot, m, "APO-like" if da.max() <= 30 else "non-apo"))
        state_str = " ".join(parts)
        rows.append(dict(replica=label, resnum=rn, resname=nm, n_novel_holo_chains=len(novel),
                         frac_apo_state=float(in_apo[sl].mean()), frac_holo_novel_state=float(in_nov[sl].mean()),
                         frac_holo_novel_h1=float(in_nov[nskip:half].mean()) if half > nskip else np.nan,
                         frac_holo_novel_h2=float(in_nov[half:].mean()),
                         frac_neither=float((~in_apo & ~in_nov)[sl].mean()),
                         n_distinct_novel_chains_visited=int(sum(m[sl].mean() > 0 for m in per_key.values())),
                         max_single_novel_chain_frac=float(max([m[sl].mean() for m in per_key.values()] or [0])),
                         first_ns_in_novel=float(time_ns[np.argmax(in_nov)]) if in_nov.any() else np.nan,
                         null_match_frac_any_novel=null_frac, frac_left_apo=float((~in_apo)[sl].mean()),
                         frac_novel_and_not_apo=float((in_nov & ~in_apo)[sl].mean()),
                         n_leave_apo_events_ge100ps=n_events, holo_states_top=state_str,
                         chi1_mean_circ=float(np.degrees(np.arctan2(np.sin(np.radians(chis[0])).mean(), np.cos(np.radians(chis[0])).mean()))),
                         chi1_sd_circ_deg=float(np.degrees(np.sqrt(-2 * np.log(max(1e-9, np.hypot(np.cos(np.radians(chis[0])).mean(), np.sin(np.radians(chis[0])).mean()))))))))
    chidf = pd.DataFrame(rows)
    # ---- RMSF (CA, after core fit), production only
    ca_ids = [ca[r] for r in sorted(ca)]
    xyz = t.xyz[nskip:, ca_ids] * 10
    rmsf = np.sqrt(np.mean(np.sum((xyz - xyz.mean(0)) ** 2, axis=2), axis=0))
    rmsfdf = pd.DataFrame({"resnum": sorted(ca), label: rmsf})
    # ---- region RMSD to crystals (no refit), min over holo chains / to 1TQN
    reg = {"FG_205_225": range(205, 226), "BC_98_125": range(98, 126), "G_226_250": range(226, 251)}
    regout = {}
    for rname, rr in reg.items():
        rr = [r for r in rr if r in ca and r in ens_res]
        ids = [ca[r] for r in rr]; ei = [ens_res.index(r) for r in rr]
        F = t.xyz[:, ids] * 10                              # frames x n x 3
        C = ensX[:, ei]                                     # chains x n x 3
        ok = ~np.isnan(C).any(axis=(1, 2))
        d = np.sqrt(((F[:, None] - C[None]) ** 2).sum(-1).mean(-1))  # frames x chains
        d[:, ~ok] = np.nan
        i_apo = ens_keys.index("1TQN_A")
        d_apo = d[:, i_apo]
        holo_cols = [i for i in range(len(ens_keys)) if ok[i] and not ens_apo[i]]
        dh = d[:, holo_cols]
        best = np.nanargmin(dh, axis=1)
        regout[rname] = dict(d_apo=d_apo, d_holo_min=dh.min(1), nearest_holo=np.array([ens_keys[holo_cols[b]] for b in best]),
                             n_apo_crystals=int(ens_apo[ok].sum()), n_holo_crystals=len(holo_cols))
        # crystal baseline: for every holo chain, rmsd to 1TQN and to its nearest OTHER holo chain
        Ch = C[holo_cols]; dm = np.sqrt(((Ch[:, None] - Ch[None]) ** 2).sum(-1).mean(-1)); np.fill_diagonal(dm, np.nan)
        cry_dapo = np.sqrt(((Ch - C[i_apo][None]) ** 2).sum(-1).mean(-1)); cry_dloo = np.nanmin(dm, axis=1)
        out[f"{rname}_crystal_delta_apo_minus_nearestOtherHolo_pcts"] = [float(np.percentile(cry_dapo - cry_dloo, p)) for p in (5, 25, 50, 75, 95)]
        out[f"{rname}_md_delta_apo_minus_nearestHolo_pcts"] = [float(np.nanpercentile((d_apo - dh.min(1))[nskip:], p)) for p in (5, 25, 50, 75, 95)]
        out[f"{rname}_crystal_frac_holo_chains_gt1A_from_1TQN"] = float((cry_dapo > 1.0).mean())
        out[f"{rname}_md_frac_frames_gt1A_from_1TQN"] = float(np.nanmean(d_apo[nskip:] > 1.0))
        out[f"{rname}_md_frac_frames_gt2A_from_1TQN"] = float(np.nanmean(d_apo[nskip:] > 2.0))
        out[f"{rname}_crystal_frac_holo_chains_gt2A_from_1TQN"] = float((cry_dapo > 2.0).mean())
        ts[f"{rname}_rmsd_to_1TQN"] = d_apo; ts[f"{rname}_rmsd_nearest_holo"] = dh.min(1)
        # crystal spread for context: rmsd of holo chains to 1TQN
        cd = np.sqrt(((C[holo_cols] - C[i_apo][None]) ** 2).sum(-1).mean(-1))
        out[f"{rname}_crystal_holo_vs_1TQN_rmsd_pcts"] = [float(np.percentile(cd, p)) for p in (5, 50, 95)]
        sl = slice(nskip, None)
        out[f"{rname}_md_vs_1TQN_mean_max"] = [float(np.nanmean(d_apo[sl])), float(np.nanmax(d_apo[sl]))]
        out[f"{rname}_frac_frames_closer_to_a_holo_than_to_1TQN"] = float(np.mean(regout[rname]["d_holo_min"][sl] < d_apo[sl]))
        out[f"{rname}_frac_frames_within_1A_of_a_holo_and_gt1A_from_1TQN"] = float(np.mean((regout[rname]["d_holo_min"][sl] < 1.0) & (d_apo[sl] > 1.0)))
    # ---- fpocket on strided, core-aligned, heavy-atom frames
    stride = max(1, int(STRIDE_PS / dt_ps))
    fr = list(range(nskip, t.n_frames, stride))
    for r in top.residues: r.resSeq = RESMAP[r.index]
    heavy = [a.index for a in top.atoms if a.element.symbol != "H"]
    tt = t.atom_slice(heavy)
    # residue numbering = crystal numbering for the residue lists
    ring_idx = [a.index for a in tt.topology.atoms if a.residue.name == "HEM" and a.name in RING]
    fe2 = [a.index for a in tt.topology.atoms if a.residue.name == "HEM" and a.name == "FE"][0]
    sg2 = [a.index for a in tt.topology.atoms if a.residue.name == "CYM" and a.name == "SG"][0]
    wd = os.path.join(TMP, label); os.makedirs(wd, exist_ok=True)
    jobs = []
    for f in fr:
        xyzA = tt.xyz[f] * 10
        ring = xyzA[ring_idx]; cen = ring.mean(0); n = np.linalg.svd(ring - cen)[2][2]
        if np.dot(n, xyzA[sg2] - xyzA[fe2]) > 0: n = -n
        distal = xyzA[fe2] + 5.0 * n
        p = f"{wd}/f{f:05d}.pdb"
        tt[f].save_pdb(p)
        jobs.append((p, distal.tolist(), f))
    with Pool(int(os.environ.get("NPROC", "8"))) as pool:
        res = pool.map(run_fpocket, jobs)
    pv = []
    cands = []
    for f, ap, pk in res:
        if ap is None: continue
        pv.append(dict(frame=f, time_ns=time_ns[f], **ap))
        cands += [dict(frame=f, **p) for p in pk]
    pvdf = pd.DataFrame(pv); pvdf.insert(0, "replica", label)
    shutil.rmtree(wd, ignore_errors=True)
    return out, chidf, rmsfdf, pd.DataFrame(ts), pvdf, cands

def run_fpocket(job):
    p, distal, f = job
    d = os.path.dirname(p)
    try:
        subprocess.run(["fpocket", "-f", p], cwd=d, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=300)
        od = p.replace(".pdb", "_out"); base = os.path.basename(p).replace(".pdb", "")
        info = open(f"{od}/{base}_info.txt").read()
        pockets = [{m.group(1).strip(): float(m.group(2)) for m in re.finditer(r"\t([A-Za-z_ \-\.\(\)/]+?)\s*:\s*(-?[\d\.]+)", blk)}
                   for blk in re.split(r"Pocket\s+\d+\s*:", info)[1:]]
        best, bn, allp = None, 0, []
        distal = np.array(distal)
        for k, pk in enumerate(pockets, 1):
            vf = f"{od}/pockets/pocket{k}_vert.pqr"
            if not os.path.exists(vf): continue
            v = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(vf) if l.startswith(("ATOM", "HETATM"))])
            af = f"{od}/pockets/pocket{k}_atm.pdb"
            resn = sorted({int(l[22:26]) for l in open(af) if l.startswith(("ATOM", "HETATM")) and l[17:20] != "HEM"})
            n = int((np.linalg.norm(v - distal, axis=1) < 8.0).sum())
            rec = dict(vol=pk.get("Volume", np.nan), mcvol=pk.get("Real volume (approximation)", np.nan), nvert=len(v), residues=resn,
                       cen=v.mean(0).tolist(), n_near_distal=n)
            if pk.get("Volume", 0) >= 60: allp.append(rec)
            if n > bn: best, bn = rec, n
        shutil.rmtree(od, ignore_errors=True); os.remove(p)
        if best is None: return f, None, []
        return f, dict(as_vol=best["vol"], as_mcvol=best["mcvol"], as_nvert=best["nvert"], as_residues=" ".join(map(str, best["residues"]))), allp
    except Exception as e:
        sys.stderr.write(f"fpocket frame {f} failed: {e!r}" + chr(10))
        return f, None, []

all_out, chis, rmsfs, tsl, pvs, candsall = {}, [], [], [], [], []
for spec in reps:
    label, rd = spec.split("=") if "=" in spec else (os.path.basename(spec), spec)
    cache = os.path.join(OUT, f"cache_{label}.pkl")
    if os.path.exists(cache):
        import pickle
        o, c, r, t_, pv, cands = pickle.load(open(cache, "rb"))
    else:
        import pickle
        o, c, r, t_, pv, cands = analyse_rep(label, os.path.join(runs_root, rd))
        pickle.dump((o, c, r, t_, pv, cands), open(cache, "wb"))
    all_out[label] = o; chis.append(c); rmsfs.append(r)
    t_.insert(0, "replica", label); tsl.append(t_); pvs.append(pv)
    for x in cands: x["replica"] = label
    candsall += cands
    print("replica done", label, o["length_ns"], "ns", flush=True)

chidf = pd.concat(chis); chidf.to_csv(f"{OUT}/md_chi_state_fractions.csv", index=False)
rm = rmsfs[0]
for r in rmsfs[1:]: rm = rm.merge(r, on="resnum", how="outer")
rm["md_mean"] = rm[[c for c in rm.columns if c != "resnum"]].mean(axis=1)
b = pd.read_csv(f"{S1}/bfactor_per_residue_normalised.csv"); pr = pd.read_csv(f"{S1}/pca_per_residue.csv")
rm = rm.merge(b[["resnum", "mean_z"]], on="resnum", how="left").merge(pr[["resnum", "rmsf_ensemble"]], on="resnum", how="left")
rm.to_csv(f"{OUT}/md_rmsf_vs_crystal.csv", index=False)
from scipy.stats import spearmanr
all_out["rmsf_spearman_md_vs_bfactor_z"] = float(spearmanr(rm.md_mean, rm.mean_z, nan_policy="omit")[0])
all_out["rmsf_spearman_md_vs_crystal_ensemble_rmsf"] = float(spearmanr(rm.md_mean, rm.rmsf_ensemble, nan_policy="omit")[0])
pd.concat(tsl).iloc[::1].to_csv(f"{OUT}/md_timeseries.csv.gz", index=False, float_format="%.3f")
pvdf = pd.concat(pvs); pvdf.to_csv(f"{OUT}/md_active_site_pocket_volume.csv", index=False)
holo = crystal_vol[~crystal_vol.apo].as_vol.dropna(); apov = crystal_vol[crystal_vol.apo].as_vol.dropna()
apo_all = apov.values
vol = dict(crystal_apo_min_max=[float(apo_all.min()), float(apo_all.max())], frac_md_frames_within_apo_crystal_range=float(((pvdf.as_vol >= apo_all.min()) & (pvdf.as_vol <= apo_all.max())).mean()), crystal_holo_pcts=[float(np.percentile(holo, p)) for p in (0, 5, 25, 50, 75, 95, 100)],
           crystal_apo_values=apov.tolist(), md_pcts=[float(np.percentile(pvdf.as_vol.dropna(), p)) for p in (0, 5, 25, 50, 75, 95, 100)],
           frac_md_frames_above_holo_p75=float((pvdf.as_vol > np.percentile(holo, 75)).mean()),
           frac_md_frames_above_holo_median=float((pvdf.as_vol > np.percentile(holo, 50)).mean()),
           frac_md_frames_within_holo_range=float(((pvdf.as_vol >= holo.min()) & (pvdf.as_vol <= holo.max())).mean()))
for lab, g in pvdf.groupby("replica"):
    vol[f"{lab}_mean_sd"] = [float(g.as_vol.mean()), float(g.as_vol.std())]
all_out["active_site_volume"] = vol

# ---- MD pocket clusters in common frame, matched to crystal clusters
clusters = []
for x in sorted(candsall, key=lambda z: -z["vol"]):
    cen = np.array(x["cen"]); rs = set(x["residues"])
    for cl in clusters:
        if np.linalg.norm(cen - cl["cen"]) < 5.0 and len(rs & cl["res"]) / max(1, len(rs | cl["res"])) > 0.25:
            cl["m"].append(x); cl["cen"] = np.mean([m["cen"] for m in cl["m"]], axis=0); break
    else:
        clusters.append(dict(cen=cen, m=[x], res=rs))
nfr = {r: len(pvdf[pvdf.replica == r]) for r in pvdf.replica.unique()}
crow = []
ccen = np.array([[float(v) for v in s.split(";")] for s in cl_cryst.centroid_xyz]) if len(cl_cryst) else np.zeros((0, 3))
for cl in sorted(clusters, key=lambda k: -len({(m["replica"], m["frame"]) for m in k["m"]})):
    fr_ = {(m["replica"], m["frame"]) for m in cl["m"]}
    if len(fr_) < 0.05 * sum(nfr.values()): continue
    rcount = {r: len({m["frame"] for m in cl["m"] if m["replica"] == r}) / nfr[r] for r in nfr}
    j = int(np.argmin(np.linalg.norm(ccen - cl["cen"], axis=1))) if len(ccen) else -1
    dj = float(np.linalg.norm(ccen[j] - cl["cen"])) if j >= 0 else np.nan
    resf = {}
    for m in cl["m"]:
        for r in m["residues"]: resf[r] = resf.get(r, 0) + 1
    crow.append(dict(cx=";".join("%.1f" % v for v in cl["cen"]), md_frame_freq_all=len(fr_) / sum(nfr.values()),
                     **{f"freq_{r}": v for r, v in rcount.items()}, vol_median=float(np.median([m["vol"] for m in cl["m"]])),
                     vol_max=float(max(m["vol"] for m in cl["m"])),
                     nearest_crystal_cluster=int(cl_cryst.cluster.iloc[j]) if j >= 0 else -1, dist_to_crystal_cluster_A=dj,
                     crystal_cluster_freq=float(cl_cryst.freq.iloc[j]) if j >= 0 else np.nan,
                     matches_crystal_cluster=bool(dj < 6.0),
                     residues_ge50pct=" ".join(str(r) for r, n in sorted(resf.items()) if n >= 0.5 * len(cl["m"]))))
pd.DataFrame(crow).to_csv(f"{OUT}/md_pocket_clusters.csv", index=False)
json.dump(all_out, open(f"{OUT}/md_summary.json", "w"), indent=1, default=lambda x: x.tolist() if hasattr(x, "tolist") else str(x))
print("MD ANALYSIS DONE", flush=True)
