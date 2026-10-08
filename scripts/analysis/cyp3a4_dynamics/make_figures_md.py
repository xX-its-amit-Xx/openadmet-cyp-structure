#!/usr/bin/env python
"""MD figures from data/processed/cyp3a4_dynamics/md  -> data/processed/cyp3a4_dynamics/figures. Local, small."""
import os, sys, json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
R = sys.argv[1] if len(sys.argv) > 1 else "data/processed/cyp3a4_dynamics"
M, S, F = f"{R}/md", f"{R}/stage1", f"{R}/figures"; os.makedirs(F, exist_ok=True)
ts = pd.read_csv(f"{M}/md_timeseries.csv.gz"); reps = sorted(ts.replica.unique())
col = {"rep1": "#4C78A8", "rep2": "#F58518", "rep3": "#54A24B"}
SING = {215: "Phe215", 212: "Arg212", 304: "Phe304", 210: "Leu210", 108: "Phe108"}
chi = pd.read_csv(f"{S}/chi_angles_per_chain.csv")
fig, ax = plt.subplots(len(SING), 2, figsize=(13, 2.3 * len(SING)))
for i, (rn, nm) in enumerate(SING.items()):
    g = chi[(chi.resnum == rn) & (~chi.apo)]
    for k, c in enumerate(("chi1", "chi2")):
        a = ax[i, k]
        for r in reps:
            d = ts[ts.replica == r]
            a.plot(d.time_ns, d[f"R{rn}_{c}"], ".", ms=1.2, color=col[r], alpha=.6)
        for y in g[c].dropna(): a.axhline(y, color="grey", lw=.2, alpha=.5)
        ap = chi[(chi.resnum == rn) & (chi.key == "1TQN_A")][c].values
        if len(ap): a.axhline(ap[0], color="red", lw=1.2)
        a.set_ylabel(f"{nm} {c}"); a.set_ylim(-180, 180) if not (c == "chi2" and nm.startswith("Phe")) else a.set_ylim(-90, 90)
ax[-1, 0].set_xlabel("time (ns)"); ax[-1, 1].set_xlabel("time (ns)")
plt.suptitle("MD side-chain chi vs ligand-bound crystals (grey lines = every holo chain, red = apo 1TQN)", y=1.0)
plt.tight_layout(); plt.savefig(f"{F}/md_chi_timeseries.png", dpi=110); plt.close()
v = pd.read_csv(f"{M}/md_active_site_pocket_volume.csv"); cv = pd.read_csv(f"{S}/crystal_active_site_pocket.csv")
fig, ax = plt.subplots(1, 3, figsize=(16, 3.8))
for r in reps:
    d = v[v.replica == r]; ax[0].plot(d.time_ns, d.as_vol, lw=.6, color=col[r], label=r)
h = cv[~cv.apo].as_vol.dropna()
ax[0].axhspan(h.quantile(.25), h.quantile(.75), color="grey", alpha=.2, label="holo crystals IQR")
for y in cv[cv.apo].as_vol.dropna(): ax[0].axhline(y, color="red", lw=.6)
ax[0].set_xlabel("time (ns)"); ax[0].set_ylabel("fpocket active-site volume (A^3)"); ax[0].legend(fontsize=7)
ax[1].hist(v.as_vol.dropna(), bins=40, density=True, alpha=.6, label="MD (3 replicas)"); ax[1].hist(h, bins=30, density=True, alpha=.5, label="holo crystals (ligand removed)")
ax[1].set_xlabel("volume (A^3)"); ax[1].legend(fontsize=8)
for r in reps:
    d = ts[ts.replica == r]
    ax[2].plot(d.time_ns, d["FG_205_225_rmsd_to_1TQN"], lw=.5, color=col[r], label=f"{r} F/G 205-225")
    ax[2].plot(d.time_ns, d["G_226_250_rmsd_to_1TQN"], lw=.5, color=col[r], ls="--", alpha=.7)
ax[2].set_xlabel("time (ns)"); ax[2].set_ylabel("CA RMSD to 1TQN, no refit (A); dashed = G helix 226-250"); ax[2].legend(fontsize=7)
plt.tight_layout(); plt.savefig(f"{F}/md_pocket_volume_and_loops.png", dpi=110); plt.close()
rm = pd.read_csv(f"{M}/md_rmsf_vs_crystal.csv")
fig, ax = plt.subplots(figsize=(11, 3.5))
ax.plot(rm.resnum, rm.md_mean, lw=1, label="MD C-alpha RMSF (mean of replicas)"); ax.plot(rm.resnum, rm.rmsf_ensemble, lw=1, label="crystal ensemble RMSF")
for lo, hi, c in ((98, 125, "#54A24B"), (205, 225, "#B279A2")): ax.axvspan(lo, hi, color=c, alpha=.15)
ax.set_xlabel("residue"); ax.set_ylabel("A"); ax.legend(); plt.tight_layout(); plt.savefig(f"{F}/md_rmsf.png", dpi=110); plt.close()
print("figures ->", F)
