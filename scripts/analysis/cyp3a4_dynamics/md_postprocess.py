#!/usr/bin/env python
"""Local post-processing of the MD summaries (no raw trajectories needed).
  (1) per-replica/per-25-ns-block occupancy of the holo chi states and time to first sustained exit from the apo rotamer
  (2) occupancy in MD of every crystal pocket cluster (targeted: centroid <5 A and residue overlap), from the per-frame pocket cache
usage: md_postprocess.py <data/processed/cyp3a4_dynamics> <cache_dir_with_cache_rep*.pkl>"""
import sys, json, glob, os, pickle
import numpy as np, pandas as pd
R, CACHE = sys.argv[1], sys.argv[2]
SING = {215: "PHE", 212: "ARG", 304: "PHE", 210: "LEU", 108: "PHE", 119: "SER", 106: "ARG"}
def adist(a, b, per): return np.abs(((a - b + per / 2.0) % per) - per / 2.0)
ts = pd.read_csv(f"{R}/md/md_timeseries.csv.gz"); hs = json.load(open(f"{R}/stage1/singled_residue_holo_states.json"))
rows = []
for rn, nm in SING.items():
    h = hs[str(rn)]
    nchi = 2 if nm in ("PHE", "ARG", "LEU") else 1
    per = np.array([360.0, 180.0 if nm == "PHE" else 360.0][:nchi])
    apo = np.array([np.nan if x is None else x for x in h["apo"]])[:nchi]
    vecs = [np.array([np.nan if c is None else c for c in (c1, c2)])[:nchi] for _, c1, c2 in h["holo"]]
    vecs = [v for v in vecs if not np.all(np.isnan(v))]
    cen = []
    for v in vecs:
        for c in cen:
            d = adist(v, c["v"], per); d = np.where(np.isnan(v) | np.isnan(c["v"]), 0, d)
            if d.max() <= 30: c["n"] += 1; break
        else: cen.append(dict(v=v, n=1))
    cen.sort(key=lambda c: -c["n"]); tot = sum(c["n"] for c in cen)
    states = [("apo(1TQN)", apo, None)] + [(f"holo#{i+1}", c["v"], c["n"] / tot) for i, c in enumerate(cen[:4])]
    for rep in sorted(ts.replica.unique()):
        d = ts[ts.replica == rep].reset_index(drop=True)
        cur = np.stack([d[f"R{rn}_chi{k+1}"].values for k in range(nchi)], 1)
        t = d.time_ns.values
        def near(v):
            x = adist(cur, v[None, :], per); x = np.where(np.isnan(v)[None, :], 0, x); return x.max(1) <= 30
        in_apo = near(apo)
        out = ~in_apo
        run = np.convolve(out.astype(int), np.ones(5, int), "valid") == 5     # 5 consecutive frames = 100 ps
        first_exit = float(t[np.argmax(run)]) if run.any() else np.nan
        for name, v, frac in states:
            occ = near(v)
            blocks = [float(occ[(t > b) & (t <= b + 25)].mean()) for b in (0, 25, 50, 75)]
            rows.append(dict(replica=rep, resnum=rn, resname=nm, state=name, state_chi=",".join("%.0f" % x for x in v),
                             holo_chain_fraction=frac, md_occupancy=float(occ.mean()), md_occ_blocks_25ns=";".join("%.2f" % b for b in blocks),
                             first_sustained_exit_from_apo_ns=first_exit,
                             apo_to_other_transitions=int((np.diff(in_apo.astype(int)) == -1).sum())))
pd.DataFrame(rows).to_csv(f"{R}/md/md_chi_states_blocks.csv", index=False)
# ---- targeted crystal cluster occupancy
cc = pd.read_csv(f"{R}/stage1/pocket_clusters_all.csv")
rows = []
caches = {os.path.basename(f)[6:10]: pickle.load(open(f, "rb")) for f in sorted(glob.glob(f"{CACHE}/cache_rep*.pkl"))}
for r in cc.itertuples():
    cen = np.array([float(x) for x in r.centroid_xyz.split(";")]); res = set(int(x) for x in str(r.residues_ge50pct).split()) if isinstance(r.residues_ge50pct, str) else set()
    rec = dict(cluster=r.cluster, median_dist_to_Fe=r.median_dist_to_Fe, crystal_freq=r.freq, crystal_freq_apo=r.freq_among_apo,
               crystal_freq_holo=r.freq_among_holo, crystal_vol_median=r.vol_median, crystal_frac_ligand_in_pocket=r.frac_with_ligand_in_pocket)
    for rep, (o, c, rm, t_, pv, cands) in caches.items():
        frames = set(); vols = []
        nfr = len(pv)
        by = {}
        for x in cands:
            if np.linalg.norm(np.array(x["cen"]) - cen) < 5.0 and len(set(x["residues"]) & res) / max(1, len(set(x["residues"]) | res)) >= 0.25:
                by.setdefault(x["frame"], []).append(x["vol"])
        rec[f"md_freq_{rep}"] = len(by) / max(1, nfr)
        rec[f"md_vol_median_{rep}"] = float(np.median([max(v) for v in by.values()])) if by else np.nan
    rec["md_freq_mean"] = float(np.mean([rec[f"md_freq_{rep}"] for rep in caches]))
    rows.append(rec)
q = pd.DataFrame(rows)
q["class"] = np.where((q.crystal_freq_holo >= 0.05) & (q.md_freq_mean < 0.02), "crystal-only (ligand-bound states; not sampled by apo MD)",
             np.where((q.md_freq_mean >= 0.5 * q.crystal_freq) & (q.md_freq_mean > 0.05), "present in MD", "rare/absent in MD"))
q.to_csv(f"{R}/md/md_vs_crystal_pocket_clusters.csv", index=False)
print(pd.DataFrame(rows).shape, q["class"].value_counts().to_dict())
