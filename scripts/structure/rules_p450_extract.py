"""Stream P450-universe poses from OneDrive one PAIR at a time, extract the frozen rule features per pose, delete the files.
Resumable: a pair is skipped if its per-pair CSV exists. Usage: python rules_p450_extract.py matched|all
Features (PREREG_rules_on_p450_universe.md): d_min (Fe to nearest ligand heavy atom), d_N (Fe to nearest ligand N), cos_az (cos of the centroid azimuth from +x).
"""
import sys, os, shutil, subprocess, time
sys.path.insert(0, "src")
import numpy as np, pandas as pd
import cypstruct.pose as P, cypstruct.xengine as X
REMOTE = "onedrive:rclone-offload/cyp-structure/offload_2026-10-04/p450_universe_poses"
TMP = "D:/cyp_scratch/p450_tmp"; OUT = "data/processed/rules_p450/pose_feats"; os.makedirs(OUT, exist_ok=True); os.makedirs(TMP, exist_ok=True)
mode = sys.argv[1] if len(sys.argv) > 1 else "matched"
s = pd.read_csv("data/processed/p450_universe/p450_poses_scored.csv")
k = pd.read_csv("data/processed/rules_p450/k1_per_pair.csv")[["pair", "pred_typeII", "truth_coordinated"]]
gap = s.groupby("pair").lddt_pli.agg(lambda x: x.max() - x.mean()).rename("gap")
pairs = k.merge(gap, left_on="pair", right_index=True)
if mode == "matched": pairs = pairs[pairs.gap >= 0.10]
pairs = pairs.sort_values("gap", ascending=False)
print(f"[{time.strftime('%H:%M:%S')}] mode={mode}: {len(pairs)} pairs", flush=True)
done = miss = 0
for pr in pairs.itertuples():
    out = f"{OUT}/{pr.pair}.csv"
    if os.path.exists(out): done += 1; continue
    d = f"{TMP}/{pr.pair}"; shutil.rmtree(d, ignore_errors=True)
    subprocess.run(["rclone", "copy", f"{REMOTE}/{pr.pair}", d, "--transfers", "8", "--quiet"], check=False, timeout=900)
    rows = []
    for r in s[s.pair == pr.pair].itertuples():
        f = f"{d}/{r.pose}"
        if not os.path.exists(f): miss += 1; continue
        try:
            c = P.load_structure(f); v = X.in_heme_frame(c)
        except Exception as ex:
            v = None
        if v is None or len(v) == 0: miss += 1; continue
        el = [e.upper() for e in c.lig_elem]; dist = np.linalg.norm(v, axis=1); ni = [i for i, e in enumerate(el) if e == "N"]
        cen = v.mean(axis=0)
        rows.append({"pair": r.pair, "pose": r.pose, "engine": r.engine, "uniprot": r.uniprot, "lddt_pli": r.lddt_pli, "pred_typeII": pr.pred_typeII,
                     "d_min": dist.min(), "d_N": dist[ni].min() if ni else np.nan, "cos_az": float(np.cos(np.arctan2(cen[1], cen[0]))), "n_lig": len(v)})
    pd.DataFrame(rows).to_csv(out, index=False); shutil.rmtree(d, ignore_errors=True); done += 1
    if done % 10 == 0: print(f"[{time.strftime('%H:%M:%S')}] {done}/{len(pairs)} pairs | poses missing/unreadable so far: {miss}", flush=True)
print(f"[{time.strftime('%H:%M:%S')}] DONE {done}/{len(pairs)} pairs | missing/unreadable poses: {miss}", flush=True)
