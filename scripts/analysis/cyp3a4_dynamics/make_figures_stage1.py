#!/usr/bin/env python
"""Stage-1 figures from data/processed/cyp3a4_dynamics/stage1 -> data/processed/cyp3a4_dynamics/figures. Local, small."""
import os, sys, json
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
R = sys.argv[1] if len(sys.argv) > 1 else "data/processed/cyp3a4_dynamics"
S, F = f"{R}/stage1", f"{R}/figures"; os.makedirs(F, exist_ok=True)
SING = {215: "Phe215", 212: "Arg212", 304: "Phe304", 210: "Leu210", 108: "Phe108", 119: "Ser119", 106: "Arg106"}
a = pd.read_csv(f"{S}/crystal_active_site_pocket.csv")
fig, ax = plt.subplots(1, 3, figsize=(15, 4))
ax[0].hist(a[~a.apo].as_vol.dropna(), bins=30, color="#4C78A8", alpha=.8, label=f"ligand-bound chains (n={int((~a.apo).sum())})")
for v in a[a.apo].as_vol.dropna(): ax[0].axvline(v, color="#E45756", lw=1)
ax[0].plot([], [], color="#E45756", label="apo chains (n=6)")
ax[0].set_xlabel("fpocket active-site pocket volume, ligand removed (A^3)"); ax[0].set_ylabel("chains"); ax[0].legend(fontsize=8)
p = pd.read_csv(f"{S}/pca_ca_scores.csv"); s = pd.read_csv(f"{S}/pca_ca_summary.csv")
ax[1].scatter(p[~p.apo].PC1, p[~p.apo].PC2, s=14, c=p[~p.apo].as_vol, cmap="viridis")
ax[1].scatter(p[p.apo].PC1, p[p.apo].PC2, s=60, marker="*", c="#E45756", label="apo")
ax[1].set_xlabel(f"PC1 ({s.var_frac[0]*100:.0f}% of C-alpha variance)"); ax[1].set_ylabel(f"PC2 ({s.var_frac[1]*100:.0f}%)"); ax[1].legend()
pr = pd.read_csv(f"{S}/pca_per_residue.csv"); b = pd.read_csv(f"{S}/bfactor_per_residue_normalised.csv")
ax[2].plot(pr.resnum, pr.rmsf_ensemble, lw=1, label="ensemble C-alpha RMSF (A)")
ax2 = ax[2].twinx(); ax2.plot(b.resnum, b.mean_z, lw=1, color="#F58518", label="B-factor z (per chain, mean)")
for lo, hi, c in ((98, 125, "#54A24B"), (205, 225, "#B279A2")): ax[2].axvspan(lo, hi, color=c, alpha=.15)
ax[2].set_xlabel("residue (green: B-C 98-125, purple: F/G 205-225)"); ax[2].set_ylabel("RMSF (A)"); ax2.set_ylabel("B z")
plt.tight_layout(); plt.savefig(f"{F}/stage1_overview.png", dpi=130); plt.close()
c = pd.read_csv(f"{S}/chi_angles_per_chain.csv")
fig, ax = plt.subplots(1, 5, figsize=(20, 4))
for k, rn in enumerate((215, 212, 304, 210, 108)):
    g = c[c.resnum == rn]
    ax[k].scatter(g[~g.apo].chi1, g[~g.apo].chi2, s=12, alpha=.6, label="holo")
    ax[k].scatter(g[g.apo].chi1, g[g.apo].chi2, s=70, marker="*", c="#E45756", label="apo chains")
    ax[k].set_title(SING[rn]); ax[k].set_xlabel("chi1"); ax[k].set_ylabel("chi2"); ax[k].set_xlim(-180, 180)
ax[0].legend(fontsize=8); plt.tight_layout(); plt.savefig(f"{F}/stage1_chi_crystal.png", dpi=130); plt.close()
print("figures ->", F)
