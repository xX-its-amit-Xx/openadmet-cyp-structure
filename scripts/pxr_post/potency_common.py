"""Shared helpers for the PXR potency-stratified post-mortem (FINDING 050).  Descriptive, post-hoc.
Tiers are FIXED before any outcome was inspected: potent pEC50>=6.0 ; moderate 5.5<=pEC50<6.0 ; weak <5.5 ; 'no_record' = no activity record (never called weak)."""
import sys, warnings; warnings.filterwarnings("ignore")
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src"))
SCR = Path("D:/cyp_scratch/pxr_post"); CACHE = SCR / "potency"; CACHE.mkdir(exist_ok=True)
OUT = ROOT / "data/processed/pxr_post"
EXCL = ("boltz1", "decaf")          # format-artefact pool sets, excluded in FINDING 045 -> 13-model pool
ANCHORS = {285: "GLN", 247: "SER", 407: "HIS", 299: "TRP", 288: "PHE", 306: "TYR", 323: "MET"}
HB_ANCH = (285, 247, 407)
def tier_of(p):
    if p != p: return "no_record"
    return "potent" if p >= 6.0 else ("moderate" if p >= 5.5 else "weak")
TIERS = ["potent", "moderate", "weak", "no_record"]
def master():
    d = pd.read_csv(OUT / "final_vs_oracle_act.csv"); d["tier"] = d.pEC50.map(tier_of); return d
def manifest():
    return pd.read_csv(SCR / "manifest.csv").drop_duplicates("sid").set_index("sid")
def kabsch(A, B):
    """R,t minimising |R A + t - B|."""
    ca, cb = A.mean(0), B.mean(0); H = (A - ca).T @ (B - cb); U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T)); R = Vt.T @ np.diag([1, 1, d]) @ U.T; return R, cb - R @ ca
def boot_ci(x, f=np.mean, n=4000, seed=0):
    x = np.asarray(x, float); x = x[~np.isnan(x)]
    if len(x) == 0: return (np.nan, np.nan, np.nan)
    rng = np.random.default_rng(seed); b = [f(x[rng.integers(0, len(x), len(x))]) for _ in range(n)]
    return (float(f(x)), float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5)))
