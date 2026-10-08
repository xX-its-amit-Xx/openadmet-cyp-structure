#!/usr/bin/env python
"""STAGE 1 -- static + elastic analysis of the CYP3A4 crystal ensemble (122 entries, 142+ chains).

Runs on Explorer inside the conda env (needs gemmi, numpy, scipy, pandas, prody, fpocket).
  python stage1_ensemble.py <rcsb_dir> <ligand_observations.csv> <apo_entry_classification.json> <outdir>

Writes small CSV/JSON only.  Bulk pocket output stays in <outdir>/fpocket_work (scratch).
"""
import sys, os, json, glob, subprocess, pickle, math, re
from collections import defaultdict
import numpy as np, pandas as pd, gemmi
from concurrent.futures import ThreadPoolExecutor

RCSB, LOBS, CLS, OUT = sys.argv[1:5]
OUT = os.path.abspath(OUT); RCSB = os.path.abspath(RCSB)
os.makedirs(OUT, exist_ok=True)
WORK = os.path.join(OUT, "fpocket_work"); os.makedirs(WORK, exist_ok=True)
SINGLED = [215, 212, 304, 210, 108, 119, 106]
REGIONS = {"N-term/A": (30, 60), "B-C loop": (98, 125), "F/G region": (205, 225), "G helix": (225, 250),
           "I helix": (295, 320), "K/beta1": (360, 400), "Cys-loop": (435, 450)}
CHI = {"ARG": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD")],
       "LYS": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD")],
       "PHE": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
       "TYR": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
       "TRP": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
       "HIS": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "ND1")],
       "LEU": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD1")],
       "ILE": [("N", "CA", "CB", "CG1"), ("CA", "CB", "CG1", "CD1")],
       "MET": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "SD")],
       "GLU": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD")],
       "GLN": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "CD")],
       "ASP": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "OD1")],
       "ASN": [("N", "CA", "CB", "CG"), ("CA", "CB", "CG", "OD1")],
       "SER": [("N", "CA", "CB", "OG")], "THR": [("N", "CA", "CB", "OG1")],
       "VAL": [("N", "CA", "CB", "CG1")], "CYS": [("N", "CA", "CB", "SG")]}
# phenyl ring flips: CD1/CD2 equivalent -> fold chi2 into [-90,90) for PHE/TYR; ASP chi2 similarly
FOLD2 = {"PHE", "TYR", "ASP"}

def wrap(a):  # deg to (-180,180]
    return (a + 180.0) % 360.0 - 180.0

def cdiff(a, b, per=360.0):
    return abs(((a - b + per / 2.0) % per) - per / 2.0)

# ----------------------------------------------------------------------------- load
cls = json.load(open(CLS))
ids = sorted(cls["entries"]); apo_ids = set(cls["apo_ids"])
lobs = pd.read_csv(LOBS)
lig_by = defaultdict(list)
for r in lobs.itertuples():
    lig_by[(r.pdb, r.chain)].append(r.code)

chains = []   # dicts
for pid in ids:
    st = gemmi.read_structure(os.path.join(RCSB, f"{pid}.cif"))
    st.remove_hydrogens()
    model = st[0]
    for ch in model:
        res = {}
        hem = []
        ligs = []
        for r in ch:
            if r.name == "HOH":
                continue
            if r.het_flag == "A":
                atoms = {}
                for a in r:
                    if a.name not in atoms:
                        atoms[a.name] = (np.array(a.pos.tolist()), a.b_iso)
                res[r.seqid.num] = (r.name, atoms)
                continue
            if r.name == "HEM":
                atoms = {a.name: (np.array(a.pos.tolist()), a.b_iso) for a in r}
                hem.append((r.seqid.num, atoms))
            elif r.het_flag == "H":
                ligs.append((r.name, [(a.name, np.array(a.pos.tolist()), a.element.name) for a in r]))
        if 442 not in res or res[442][0] != "CYS" or not hem or "SG" not in res[442][1]:
            continue
        sg = res[442][1]["SG"][0]
        hem.sort(key=lambda h: np.linalg.norm(h[1]["FE"][0] - sg) if "FE" in h[1] else 99)
        hnum, hatoms = hem[0]
        if "FE" not in hatoms:
            continue
        fe = hatoms["FE"][0]
        if np.linalg.norm(fe - sg) > 3.6:
            continue
        keep = set(lig_by.get((pid, ch.name), []))
        lig_atoms = [(n, p, e) for (c, al) in ligs if c in keep for (n, p, e) in al]
        chains.append(dict(key=f"{pid}_{ch.name}", pdb=pid, chain=ch.name, apo=pid in apo_ids,
                           res=res, hem=hatoms, fe=fe, sg=sg, lig_atoms=lig_atoms,
                           ligcodes=sorted(keep), res_res=st.resolution))
print("chains kept:", len(chains), "entries:", len({c['pdb'] for c in chains}), flush=True)
KEYS = [c["key"] for c in chains]
ref = next(c for c in chains if c["key"] == "1TQN_A")

# ----------------------------------------------------------------------------- superposition
def ca(c, rn):
    return c["res"][rn][1]["CA"][0] if rn in c["res"] and "CA" in c["res"][rn][1] else None

def kabsch(P, Q):  # find R,t minimizing |R P + t - Q|
    pc, qc = P.mean(0), Q.mean(0)
    H = (P - pc).T @ (Q - qc)
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    R = Vt.T @ np.diag([1, 1, d]) @ U.T
    return R, qc - R @ pc

common = [rn for rn in range(30, 500) if all(ca(c, rn) is not None for c in [ref])]
# generalized Procrustes on residues present in >=90% chains
cnt = {rn: sum(ca(c, rn) is not None for c in chains) for rn in range(25, 505)}
PCA_RES = [rn for rn in range(30, 500) if cnt[rn] >= 0.9 * len(chains)]
print("residues present in >=90% chains:", len(PCA_RES), flush=True)
core = [rn for rn in PCA_RES]
for it in range(4):
    refpts = np.array([ca(ref, rn) for rn in core]) if it == 0 else meanpts[[PCA_RES.index(r) for r in core]]
    devs = []
    xf = {}
    for c in chains:
        rr = [rn for rn in core if ca(c, rn) is not None]
        P = np.array([ca(c, rn) for rn in rr]); Q = refpts[[core.index(rn) for rn in rr]]
        R, t = kabsch(P, Q); xf[c["key"]] = (R, t)
    # mean structure over PCA_RES with fill
    allpts = np.full((len(chains), len(PCA_RES), 3), np.nan)
    for i, c in enumerate(chains):
        R, t = xf[c["key"]]
        for j, rn in enumerate(PCA_RES):
            p = ca(c, rn)
            if p is not None:
                allpts[i, j] = R @ p + t
    meanpts = np.nanmean(allpts, axis=0)
    rms_res = np.sqrt(np.nanmean(np.sum((allpts - meanpts) ** 2, axis=2), axis=0))
    core = [rn for rn, v in zip(PCA_RES, rms_res) if v < 1.2]
    print("iter", it, "core size", len(core), flush=True)
# final transform onto the mean-core frame
refpts = meanpts[[PCA_RES.index(r) for r in core]]
for c in chains:
    rr = [rn for rn in core if ca(c, rn) is not None]
    P = np.array([ca(c, rn) for rn in rr]); Q = refpts[[core.index(rn) for rn in rr]]
    c["R"], c["t"] = kabsch(P, Q)
    c["core_rmsd"] = float(np.sqrt(np.mean(np.sum((P @ c["R"].T + c["t"] - Q) ** 2, axis=1))))
json.dump({"core_residues": core, "n_core": len(core)}, open(f"{OUT}/rigid_core.json", "w"))
def tx(c, x):
    return x @ c["R"].T + c["t"]

# ----------------------------------------------------------------------------- heme frame / distal point
def heme_frame(c):
    h = c["hem"]
    ring = [v[0] for k, v in h.items() if k in ("NA", "NB", "NC", "ND", "C1A", "C2A", "C3A", "C4A", "C1B", "C2B",
                                               "C3B", "C4B", "C1C", "C2C", "C3C", "C4C", "C1D", "C2D", "C3D", "C4D",
                                               "CHA", "CHB", "CHC", "CHD")]
    ring = np.array(ring); cen = ring.mean(0)
    n = np.linalg.svd(ring - cen)[2][2]
    if np.dot(n, c["sg"] - c["fe"]) > 0:
        n = -n
    return n
for c in chains:
    c["hn"] = heme_frame(c)
    c["distal"] = c["fe"] + 5.0 * c["hn"]

# ----------------------------------------------------------------------------- write PDB (protein+HEM, no ligand/water) + fpocket
def write_pdb(c, path):
    lines = []; i = 1
    for rn in sorted(c["res"]):
        nm, at = c["res"][rn]
        for an, (p, b) in at.items():
            el = an[0] if not an[0].isdigit() else an[1]
            lines.append("ATOM  %5d %-4s %3s A%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s" %
                         (i % 100000, an if len(an) == 4 else " " + an, nm, rn, p[0], p[1], p[2], 1.0, b, el)); i += 1
    for an, (p, b) in c["hem"].items():
        el = "FE" if an == "FE" else re.sub(r"[^A-Z]", "", an)[0]
        lines.append("HETATM%5d %-4s %3s B%4d    %8.3f%8.3f%8.3f%6.2f%6.2f          %2s" %
                     (i % 100000, an if len(an) == 4 else " " + an, "HEM", 600, p[0], p[1], p[2], 1.0, b, el.rjust(2))); i += 1
    lines.append("END")
    open(path, "w").write("\n".join(lines) + "\n")

def run_fp(c):
    d = os.path.join(WORK, c["key"]); os.makedirs(d, exist_ok=True)
    pdb = os.path.join(d, "in.pdb"); write_pdb(c, pdb)
    out = os.path.join(d, "in_out")
    if not os.path.exists(os.path.join(out, "in_info.txt")):
        subprocess.run(["fpocket", "-f", pdb], cwd=d, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=600)
    return c["key"]

with ThreadPoolExecutor(8) as ex:
    list(ex.map(run_fp, chains))
print("fpocket done", flush=True)

def parse_pockets(c):
    d = os.path.join(WORK, c["key"], "in_out")
    info = open(os.path.join(d, "in_info.txt")).read()
    pockets = []
    for blk in re.split(r"Pocket\s+\d+\s*:", info)[1:]:
        pockets.append({m.group(1).strip(): float(m.group(2)) for m in re.finditer(r"\t([A-Za-z_ \-\.\(\)/]+?)\s*:\s*(-?[\d\.]+)", blk)})
    out = []
    for k in range(1, len(pockets) + 1):
        vf = os.path.join(d, "pockets", f"pocket{k}_vert.pqr"); af = os.path.join(d, "pockets", f"pocket{k}_atm.pdb")
        if not os.path.exists(vf):
            continue
        v = np.array([[float(l[30:38]), float(l[38:46]), float(l[46:54])] for l in open(vf) if l.startswith(("ATOM", "HETATM"))])
        resn = sorted({int(l[22:26]) for l in open(af) if l.startswith(("ATOM", "HETATM")) and l[17:20] != "HEM"})
        p = pockets[k - 1]
        out.append(dict(idx=k, vol=p.get("Volume", np.nan), mcvol=p.get("Real volume (approximation)", np.nan),
                        score=p.get("Score", np.nan), drug=p.get("Druggability Score", np.nan),
                        nvert=len(v), verts=v, residues=resn))
    return out

POCK = {}
for c in chains:
    POCK[c["key"]] = parse_pockets(c)

# active-site pocket per chain = pocket with most vertices within 8 A of distal point above Fe
rows = []
for c in chains:
    best, bn = None, 0
    for p in POCK[c["key"]]:
        n = int((np.linalg.norm(p["verts"] - c["distal"], axis=1) < 8.0).sum())
        if n > bn:
            best, bn = p, n
    lig_in = None
    r = dict(key=c["key"], pdb=c["pdb"], chain=c["chain"], apo=c["apo"], ligands=";".join(c["ligcodes"]),
             resolution=c["res_res"], core_rmsd=c["core_rmsd"], n_pockets=len(POCK[c["key"]]),
             as_vol=best["vol"] if best else np.nan, as_nvert=best["nvert"] if best else 0,
             as_mcvol=best["mcvol"] if best else np.nan, as_score=best["score"] if best else np.nan,
             as_residues=" ".join(map(str, best["residues"])) if best else "")
    rows.append(r)
asdf = pd.DataFrame(rows); asdf.to_csv(f"{OUT}/crystal_active_site_pocket.csv", index=False)
print(asdf.groupby("apo").as_vol.describe(), flush=True)

# ----------------------------------------------------------------------------- cryptic-pocket clustering (all pockets, common frame)
cand = []
for c in chains:
    for p in POCK[c["key"]]:
        if p["vol"] < 60: continue
        cen = tx(c, p["verts"]).mean(0)
        feR = tx(c, c["fe"][None])[0]
        if np.linalg.norm(cen - feR) > 40: pass
        occ = False
        if c["lig_atoms"]:
            la = tx(c, np.array([a[1] for a in c["lig_atoms"]]))
            dmin = np.min(np.linalg.norm(tx(c, p["verts"])[:, None, :] - la[None, :, :], axis=2))
            occ = bool(dmin < 3.0)
        cand.append(dict(key=c["key"], pdb=c["pdb"], apo=c["apo"], cen=cen, vol=p["vol"], res=set(p["residues"]),
                         ligand_occupies=occ, ligs=c["ligcodes"], dfe=float(np.linalg.norm(cen - tx(c, c["fe"][None])[0]))))
cand.sort(key=lambda x: -x["vol"])
clusters = []
for x in cand:
    for cl in clusters:
        if np.linalg.norm(x["cen"] - cl["cen"]) < 5.0 and len(x["res"] & cl["res"]) / max(1, len(x["res"] | cl["res"])) > 0.25:
            cl["members"].append(x); cl["res"] |= x["res"]; cl["cen"] = np.mean([m["cen"] for m in cl["members"]], axis=0); break
    else:
        clusters.append(dict(cen=x["cen"].copy(), members=[x], res=set(x["res"])))
tot = len(chains); napo = sum(c["apo"] for c in chains)
crow = []
allligs = defaultdict(int)
for c in chains:
    for l in c["ligcodes"]: allligs[l] += 1
for ci, cl in enumerate(sorted(clusters, key=lambda k: -len({m["key"] for m in k["members"]}))):
    keys = {m["key"] for m in cl["members"]}
    if len(keys) < 3: continue
    resfreq = defaultdict(int)
    for m in cl["members"]:
        for r in m["res"]: resfreq[r] += 1
    top = sorted([r for r, f in resfreq.items() if f >= 0.5 * len(cl["members"])])
    lig_with = defaultdict(int)
    for m in cl["members"]:
        for l in m["ligs"]: lig_with[l] += 1
    # enrichment: ligands present in chains with the pocket vs all chains (fraction of that ligand's chains having it)
    enr = sorted([(l, n, allligs[l]) for l, n in lig_with.items() if allligs[l] >= 2 and n / allligs[l] >= 0.8 and n >= 2],
                 key=lambda t: -t[1])
    vols = [m["vol"] for m in cl["members"]]
    feR_d = np.median([m["dfe"] for m in cl["members"]])
    crow.append(dict(cluster=ci, centroid_xyz=";".join("%.1f" % v for v in cl["cen"]), median_dist_to_Fe=round(float(feR_d), 1),
                     n_chains=len(keys), freq=round(len(keys) / tot, 3), n_apo=len({m["key"] for m in cl["members"] if m["apo"]}),
                     freq_among_apo=round(len({m["key"] for m in cl["members"] if m["apo"]}) / napo, 3),
                     freq_among_holo=round(len({m["key"] for m in cl["members"] if not m["apo"]}) / (tot - napo), 3),
                     vol_median=round(float(np.median(vols)), 1), vol_max=round(float(np.max(vols)), 1),
                     frac_with_ligand_in_pocket=round(float(np.mean([m["ligand_occupies"] for m in cl["members"]])), 3),
                     residues_ge50pct=" ".join(map(str, top)),
                     ligands_in_chains=";".join(f"{l}:{n}" for l, n in sorted(lig_with.items(), key=lambda t: -t[1])[:12]),
                     ligands_that_nearly_always_carry_it=";".join(f"{l}:{n}/{t}" for l, n, t in enr[:12])))
cdf = pd.DataFrame(crow); cdf.to_csv(f"{OUT}/pocket_clusters_all.csv", index=False)
mrows = []
for ci, cl in enumerate(sorted(clusters, key=lambda k: -len({m["key"] for m in k["members"]}))):
    if len({m["key"] for m in cl["members"]}) < 3: continue
    for m in cl["members"]:
        mrows.append(dict(cluster=ci, key=m["key"], apo=m["apo"], vol=m["vol"], ligand_occupies=m["ligand_occupies"],
                          ligands=";".join(m["ligs"]), dist_to_Fe=m["dfe"]))
pd.DataFrame(mrows).to_csv(f"{OUT}/pocket_cluster_members.csv", index=False)
print(cdf[["cluster", "median_dist_to_Fe", "n_chains", "freq", "freq_among_apo", "vol_median"]].head(30).to_string(), flush=True)

# ----------------------------------------------------------------------------- PCA of CA ensemble
X = allpts.copy()   # chains x residues x 3 in iterated frame (recomputed with final core below)
for i, c in enumerate(chains):
    for j, rn in enumerate(PCA_RES):
        p = ca(c, rn)
        X[i, j] = tx(c, p) if p is not None else np.nan
EXT_RES = [rn for rn in range(30, 501) if cnt.get(rn, sum(ca(c, rn) is not None for c in chains)) >= 0.3 * len(chains)]
X_ext = np.full((len(chains), len(EXT_RES), 3), np.nan)
for i, c in enumerate(chains):
    for j, rn in enumerate(EXT_RES):
        p = ca(c, rn)
        if p is not None: X_ext[i, j] = tx(c, p)
pd.DataFrame({"resnum": range(30, 501), "n_chains_resolved": [sum(ca(c, rn) is not None for c in chains) for rn in range(30, 501)]}).assign(
    frac=lambda d: d.n_chains_resolved / len(chains)).to_csv(f"{OUT}/ca_coverage_per_residue.csv", index=False)
np.savez_compressed(f"{OUT}/ensemble_aligned_ca.npz", keys=np.array(KEYS), res=np.array(PCA_RES), X=X.astype(np.float32),
                    res_ext=np.array(EXT_RES), X_ext=X_ext.astype(np.float32),
                    core=np.array(core), core_xyz=refpts.astype(np.float32),
                    apo=np.array([c["apo"] for c in chains]),
                    fe=np.array([tx(c, c["fe"][None])[0] for c in chains]), distal=np.array([tx(c, c["distal"][None])[0] for c in chains]),
                    as_vol=asdf.as_vol.values)
Xm = np.nanmean(X, axis=0)
for i in range(X.shape[0]):   # fill gaps with mean
    m = np.isnan(X[i, :, 0]); X[i, m] = Xm[m]
D = (X - Xm).reshape(len(chains), -1)
U, S, Vt = np.linalg.svd(D, full_matrices=False)
var = S ** 2 / np.sum(S ** 2)
pcs = U * S
npc = 10
def amp_of(amp, r):
    return float(amp[PCA_RES.index(r)]) if r in PCA_RES else float("nan")
pc_rows = []
for k in range(npc):
    load = Vt[k].reshape(-1, 3); amp = np.linalg.norm(load, axis=1)
    reg = {}
    for rname, (a, b) in REGIONS.items():
        m = [i for i, rn in enumerate(PCA_RES) if a <= rn <= b]
        reg[rname] = float(np.sqrt(np.mean(amp[m] ** 2))) if m else np.nan
    top = np.argsort(-amp)[:12]
    ap = np.array([c["apo"] for c in chains])
    pc_rows.append(dict(pc=k + 1, var_frac=float(var[k]), cum=float(var[:k + 1].sum()),
                        apo_mean_score=float(pcs[ap, k].mean()), holo_mean_score=float(pcs[~ap, k].mean()),
                        holo_sd=float(pcs[~ap, k].std()),
                        top_residues=" ".join(str(PCA_RES[i]) for i in top),
                        **{f"amp_{r}": v for r, v in reg.items()},
                        F215=amp_of(amp, 215), R212=amp_of(amp, 212), F304=amp_of(amp, 304)))
pd.DataFrame(pc_rows).to_csv(f"{OUT}/pca_ca_summary.csv", index=False)
pd.DataFrame({"key": KEYS, "apo": [c["apo"] for c in chains], **{f"PC{k+1}": pcs[:, k] for k in range(npc)},
              "as_vol": asdf.as_vol.values, "ligands": [";".join(c["ligcodes"]) for c in chains]}).to_csv(f"{OUT}/pca_ca_scores.csv", index=False)
from scipy.stats import spearmanr
corr = {f"PC{k+1}": spearmanr(pcs[:, k], asdf.as_vol.values, nan_policy="omit") for k in range(5)}
json.dump({f: [float(v[0]), float(v[1])] for f, v in corr.items()}, open(f"{OUT}/pca_vs_active_site_volume_spearman.json", "w"))
pd.DataFrame({"resnum": PCA_RES, **{f"pc{k+1}_amp": np.linalg.norm(Vt[k].reshape(-1, 3), axis=1) for k in range(3)},
              "rmsf_ensemble": np.sqrt(np.mean(np.sum((X - Xm) ** 2, axis=2), axis=0))}).to_csv(f"{OUT}/pca_per_residue.csv", index=False)
print(pd.DataFrame(pc_rows)[["pc", "var_frac", "cum", "apo_mean_score", "holo_mean_score", "top_residues"]].to_string(), flush=True)

# ----------------------------------------------------------------------------- ANM
from prody import ANM, calcOverlap, Vector
def anm_for(key, tag):
    c = chains[KEYS.index(key)]
    rr = [rn for rn in range(30, 501) if ca(c, rn) is not None]
    xyz = np.array([ca(c, rn) for rn in rr])
    a = ANM(tag); a.buildHessian(xyz, cutoff=15.0, gamma=1.0); a.calcModes(n_modes=20)
    return c, rr, xyz, a

# pocket-lining residues: ligand-contact union (>=4 chains, <=4.5 A)
contact = defaultdict(int)
for c in chains:
    if not c["lig_atoms"]: continue
    la = np.array([a[1] for a in c["lig_atoms"]])
    for rn, (nm, at) in c["res"].items():
        if 30 <= rn <= 500 and any(np.min(np.linalg.norm(la - p, axis=1)) <= 4.5 for p, b in at.values()):
            contact[rn] += 1
LINING = sorted(r for r, n in contact.items() if n >= 4)
json.dump({"lining_residues_ge4chains": LINING, "contact_counts": {int(k): v for k, v in contact.items()}}, open(f"{OUT}/pocket_lining_residues.json", "w"))
print("lining residues:", len(LINING), flush=True)

def spread(xyz, rr):
    idx = [rr.index(r) for r in LINING if r in rr]
    P = xyz[idx]; d = np.linalg.norm(P[:, None] - P[None], axis=2)
    return d[np.triu_indices(len(idx), 1)].mean()

# choose holo entries: widest-volume chain, a ketoconazole-ish mid chain, ritonavir (3NXU) if present
full_fg = {c["key"] for c in chains if all(ca(c, rn) is not None for rn in range(205, 226)) and all(ca(c, rn) is not None for rn in range(98, 126))}
holo = asdf[(~asdf.apo) & asdf.key.isin(full_fg)].dropna(subset=["as_vol"]).sort_values("as_vol")
picks = ["1TQN_A", holo.iloc[-1].key, holo.iloc[len(holo) // 2].key]
if "3NXU_A" in KEYS: picks.append("3NXU_A")
picks = list(dict.fromkeys(picks))
anm_rows = []; modes_out = {}
for key in picks:
    c, rr, xyz, a = anm_for(key, key)
    base = spread(xyz, rr)
    cen = xyz.mean(0)
    # apo->this overlap: only meaningful for holo picks
    for m in range(20):
        v = a[m].getEigvec().reshape(-1, 3)
        v = v / np.sqrt(np.mean(np.sum(v ** 2, axis=1)))  # 1 A RMS CA displacement
        dS = (spread(xyz + v, rr) - spread(xyz - v, rr)) / 2
        amp = np.linalg.norm(v, axis=1)
        regs = {}
        for rname, (lo, hi) in REGIONS.items():
            mm = [i for i, rn in enumerate(rr) if lo <= rn <= hi]
            regs[f"amp_{rname}"] = float(np.mean(amp[mm])) if mm else np.nan
        # distal-point accessibility change: min CA distance of F/G (205-225) and B-C (98-125) to heme Fe along mode
        fe = c["fe"]
        def mind(x, lo, hi): return min(np.linalg.norm(x[rr.index(r)] - fe) for r in range(lo, hi + 1) if r in rr)
        row = dict(entry=key, mode=m + 1, eigval=float(a[m].getEigval()), var_frac=float(a.getVariances()[m] / a.getVariances().sum()),
                   d_pocket_spread_per_1A=float(dS), F215_amp=float(amp[rr.index(215)]), R212_amp=float(amp[rr.index(212)]),
                   F304_amp=float(amp[rr.index(304)]), L210_amp=float(amp[rr.index(210)]), F108_amp=float(amp[rr.index(108)]),
                   dFG_to_Fe=float((mind(xyz + v, 205, 225) - mind(xyz - v, 205, 225)) / 2),
                   dBC_to_Fe=float((mind(xyz + v, 98, 125) - mind(xyz - v, 98, 125)) / 2), **regs)
        anm_rows.append(row)
    modes_out[key] = (rr, a)
anmdf = pd.DataFrame(anm_rows); anmdf.to_csv(f"{OUT}/anm_modes.csv", index=False)

# overlaps of apo ANM modes with apo->holo displacement (on common residues, in the common frame)
ov_rows = []
rr0, a0 = modes_out["1TQN_A"]
c0 = ref
for key in picks[1:]:
    c = chains[KEYS.index(key)]
    rr = [r for r in rr0 if ca(c, r) is not None]
    d = np.array([tx(c, ca(c, r)) - tx(c0, ca(c0, r)) for r in rr])
    idx = [rr0.index(r) for r in rr]
    dv = d.reshape(-1); dv = dv / np.linalg.norm(dv)
    ovs = []
    for m in range(20):
        v = a0[m].getEigvec().reshape(-1, 3)[idx].reshape(-1); v = v / np.linalg.norm(v)
        ovs.append(abs(float(np.dot(v, dv))))
    cum = np.sqrt(np.cumsum(np.square(ovs)))
    ov_rows.append(dict(holo=key, apo_to_holo_ca_rmsd=float(np.sqrt(np.mean(np.sum(d ** 2, axis=1)))),
                        best_mode=int(np.argmax(ovs)) + 1, best_overlap=float(np.max(ovs)),
                        cum_overlap_top5=float(cum[4]), cum_overlap_top10=float(cum[9]), cum_overlap_top20=float(cum[19]),
                        overlaps=";".join("%.2f" % o for o in ovs)))
pd.DataFrame(ov_rows).to_csv(f"{OUT}/anm_apo_to_holo_overlap.csv", index=False)
# overlap of ANM modes with PCs
pcvec = {k: Vt[k] for k in range(5)}
rows = []
idx = [PCA_RES.index(r) for r in rr0 if r in PCA_RES]
rr_in = [r for r in rr0 if r in PCA_RES]
sel = [rr0.index(r) for r in rr_in]
for k in range(5):
    pv = Vt[k].reshape(-1, 3)[idx].reshape(-1); pv /= np.linalg.norm(pv)
    ovs = []
    for m in range(20):
        v = a0[m].getEigvec().reshape(-1, 3)[sel].reshape(-1); v /= np.linalg.norm(v)
        ovs.append(abs(float(np.dot(v, pv))))
    rows.append(dict(pc=k + 1, best_anm_mode=int(np.argmax(ovs)) + 1, best_overlap=max(ovs), overlaps=";".join("%.2f" % o for o in ovs)))
pd.DataFrame(rows).to_csv(f"{OUT}/anm_vs_pca_overlap.csv", index=False)
print(anmdf[anmdf.entry == "1TQN_A"].sort_values("d_pocket_spread_per_1A", key=abs, ascending=False)
      .head(6)[["mode", "var_frac", "d_pocket_spread_per_1A", "dFG_to_Fe", "dBC_to_Fe", "F215_amp", "amp_F/G region", "amp_B-C loop"]].to_string(), flush=True)

# ----------------------------------------------------------------------------- B-factors (normalised per chain)
bz = np.full((len(chains), 501), np.nan)
for i, c in enumerate(chains):
    vals = {rn: np.mean([b for _, b in at.values()]) for rn, (nm, at) in c["res"].items() if 30 <= rn <= 500}
    arr = np.array(list(vals.values()))
    med = np.median(arr); mad = 1.4826 * np.median(np.abs(arr - med))
    if mad < 1e-6: continue
    for rn, v in vals.items():
        bz[i, rn] = (v - med) / mad
bdf = pd.DataFrame({"resnum": range(30, 501), "mean_z": np.nanmean(bz[:, 30:501], axis=0), "sd_z": np.nanstd(bz[:, 30:501], axis=0),
                    "n": np.sum(~np.isnan(bz[:, 30:501]), axis=0),
                    "mean_z_apo": np.nanmean(bz[[c["apo"] for c in chains]][:, 30:501], axis=0),
                    "mean_z_holo": np.nanmean(bz[[not c["apo"] for c in chains]][:, 30:501], axis=0)})
bdf["rank_pct"] = bdf.mean_z.rank(pct=True)
bdf.to_csv(f"{OUT}/bfactor_per_residue_normalised.csv", index=False)

# ----------------------------------------------------------------------------- chi angles
def chis(c, rn):
    nm, at = c["res"][rn]
    out = []
    for q in CHI.get(nm, []):
        if all(a in at for a in q):
            ang = math.degrees(gemmi.calculate_dihedral(*[gemmi.Position(*at[a][0]) for a in q]))
            out.append(ang)
        else:
            out.append(np.nan)
    if nm in FOLD2 and len(out) > 1 and not np.isnan(out[1]):
        out[1] = ((out[1] + 90.0) % 180.0) - 90.0
    return nm, out

chi_rows = []
res_set = sorted(set(LINING) | set(SINGLED))
for c in chains:
    for rn in res_set:
        if rn not in c["res"]: continue
        nm, ch = chis(c, rn)
        chi_rows.append(dict(key=c["key"], apo=c["apo"], resnum=rn, resname=nm, chi1=ch[0] if len(ch) > 0 else np.nan,
                             chi2=ch[1] if len(ch) > 1 else np.nan, in_contact=False))
chdf = pd.DataFrame(chi_rows); chdf.to_csv(f"{OUT}/chi_angles_per_chain.csv", index=False)
def csd(a):
    a = np.radians(np.asarray(a)[~np.isnan(a)]);
    if len(a) < 2: return np.nan
    R = np.hypot(np.cos(a).mean(), np.sin(a).mean())
    return float(np.degrees(np.sqrt(-2 * np.log(max(R, 1e-9)))))
summ = []
for rn in res_set:
    sub = chdf[chdf.resnum == rn]
    if sub.empty: continue
    nm = sub.resname.iloc[0]
    apo = sub[sub.key == "1TQN_A"]
    ref_chi = apo[["chi1", "chi2"]].values[0] if len(apo) else None
    holo = sub[~sub.apo]
    far = 0; nn = 0
    states = []
    for r in holo.itertuples():
        v = np.array([r.chi1, r.chi2])
        if np.all(np.isnan(v)): continue
        nn += 1
        if ref_chi is not None:
            dd = [cdiff(v[k], ref_chi[k], 180.0 if (k == 1 and nm in FOLD2) else 360.0) for k in range(2) if not np.isnan(v[k]) and not np.isnan(ref_chi[k])]
            far += int(max(dd) > 30) if dd else 0
        for s in states:
            if max([cdiff(v[k], s["v"][k], 180.0 if (k == 1 and nm in FOLD2) else 360.0) for k in range(2) if not np.isnan(v[k]) and not np.isnan(s["v"][k])] or [0]) <= 30:
                s["n"] += 1; break
        else:
            states.append(dict(v=v, n=1))
    summ.append(dict(resnum=rn, resname=nm, n_holo_chains=nn, chi1_circ_sd_holo=csd(holo.chi1.values),
                     chi2_circ_sd_holo=csd(holo.chi2.values) if sub.chi2.notna().any() else np.nan,
                     apo1TQN_chi1=ref_chi[0] if ref_chi is not None else np.nan, apo1TQN_chi2=ref_chi[1] if ref_chi is not None else np.nan,
                     frac_holo_chains_gt30deg_from_apo=far / nn if nn else np.nan,
                     n_distinct_holo_states_30deg=len(states), top_state_frac=max([s["n"] for s in states]) / nn if states else np.nan,
                     lining=rn in LINING, singled=rn in SINGLED, n_contact_chains=contact.get(rn, 0)))
sdf = pd.DataFrame(summ); sdf.to_csv(f"{OUT}/chi_variability_summary.csv", index=False)
print(sdf[sdf.singled].to_string(), flush=True)
# holo-novel states per singled residue (for later MD comparison): all unique holo chi vectors
novel = {}
for rn in SINGLED:
    sub = chdf[(chdf.resnum == rn)]
    a = sub[sub.key == "1TQN_A"][["chi1", "chi2"]].values[0].tolist() if (sub.key == "1TQN_A").any() else None
    novel[rn] = dict(resname=sub.resname.iloc[0] if len(sub) else None, apo=a,
                     holo=[[r.key, r.chi1, r.chi2] for r in sub[~sub.apo].itertuples()])
json.dump(novel, open(f"{OUT}/singled_residue_holo_states.json", "w"), default=lambda x: None if x != x else x)
pickle.dump(dict(fe_frame={c["key"]: (c["fe"].tolist(), c["hn"].tolist()) for c in chains}), open(f"{OUT}/heme_frames.pkl", "wb"))
print("STAGE1 DONE", flush=True)
