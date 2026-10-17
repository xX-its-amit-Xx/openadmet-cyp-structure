"""Pipeline positive control (NOT a gate, not tuned): score the same G1 queries against the index with NO family exclusion
(leaky on purpose).  If the scorer and frames are correct, the percentile of the crystal pose must rise when the
query's own family is present.  Also reports the family-excluded result recomputed independently as a regression check.
    python s5b_control.py <work_dir>"""
import sys, json
from pathlib import Path
import numpy as np, pandas as pd
sys.path.insert(0, str(Path(__file__).parent))
from prior import *

W = Path(sys.argv[1]); OUT = W / "results"
rec, st = load_records(W); st = attach_flags(st, W); sw = st.w.values.astype(np.float32)
out = {}
for name, qd, col in (("PXR", "q_pxr", "fam_nr"), ("CYP3A4", "q_cyp", "fam_p450")):
    info = pd.read_csv(W / qd / "info.csv")
    for variant, mask in (("no_exclusion_LEAKY", np.ones(len(st), bool)), ("family_excluded", ~st[col].values)):
        T, _ = build_T(rec, sw, mask)
        pcs = []
        for lid in info.lid:
            z = np.load(W / qd / f"{lid}.npz")
            n = len(z["kinds"])
            if n < 2:
                continue
            up, sc = pose_scores(T, z["pose"].astype(np.int64), z["A"], z["Rt"], z["Rb"], z["K"], z["L"])
            full = np.full(n, FLOOR); full[up] = sc
            pcs.append(pct(full[0], full[1:]))
        out[f"{name}_{variant}"] = dict(n=len(pcs), median=float(np.median(pcs)), mean=float(np.mean(pcs)))
        print(name, variant, out[f"{name}_{variant}"], flush=True)
        del T
json.dump(out, open(OUT / "g1_control.json", "w"), indent=1)
