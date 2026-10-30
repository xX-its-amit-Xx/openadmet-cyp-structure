"""A8 independence-from-Protenix-v2 analysis (PREREG_engine_bakeoff.md AMENDMENT A8, 'Independence' paragraph a-c).
python scripts/engines/a8_independence.py MOL1_SCORES.csv PROTENIX_SCORES.csv [more protenix csvs]
(a) per-ligand Spearman rho Mol-1 vs Protenix-v2 of mean LDDT-PLI and of oracle (A2b scores carry no native ranking field, so the top-1 pick is not compared);
(b) the same for Boltz(10) vs Mol-1 and Boltz(10) vs Protenix-v2;
(c) PB-gated union-oracle gain of adding Mol-1 to Boltz(10)+Protenix(10) vs adding the 10 extra Boltz samples to the same set; Boltz draws seed 7 and seed 11 (a4_controls.py convention).
Ligand-bootstrap CIs, 20,000 draws, seed 1. Restricted to ligands present in both engine files."""
import sys, numpy as np, pandas as pd
from scipy.stats import spearmanr
m = pd.read_csv(sys.argv[1]); p = pd.concat([pd.read_csv(f) for f in sys.argv[2:]])
b = pd.read_csv('data/processed/poses_scored_val87b.csv'); b = b[b.arm == 'unsteered'].copy()
pb = pd.read_csv('data/processed/engines/boltz_pb.csv'); pb['sample'] = pb.file.str.replace('input_model_', '').str.replace('.cif', '').astype(int)
b['sample'] = b['sample'].astype(str).str.replace('input_model_', '').astype(int)
b = b.merge(pb[['ligand', 'sample', 'pb_status']], on=['ligand', 'sample'], how='left')
ligs = sorted(set(m.ligand) & set(p.ligand))
def gated(df):
    q = df[df.pb_status == 'pass'].lddt_pli; return float(q.max()) if len(q) else 0.0
def ci(x, n=20000):
    x = np.asarray(x); s = np.random.default_rng(1).choice(x, (n, len(x))).mean(1); return np.round(np.percentile(s, [2.5, 97.5]), 4)
print(f'n ligands in both = {len(ligs)}')
for seed in (7, 11):
    rng = np.random.default_rng(seed); rows = []
    for l in ligs:
        bl = b[b.ligand == l].sort_values('sample'); idx = rng.choice(len(bl), 10, replace=False); b10 = bl.iloc[idx]; bx = bl.drop(bl.index[idx])
        ml, pl = m[m.ligand == l], p[p.ligand == l]
        base = pd.concat([b10, pl])
        rows.append(dict(ligand=l, m_mean=ml.lddt_pli.mean(), m_or=ml.lddt_pli.max(), p_mean=pl.lddt_pli.mean(), p_or=pl.lddt_pli.max(),
                         b_mean=b10.lddt_pli.mean(), b_or=b10.lddt_pli.max(),
                         g_m=gated(pd.concat([base, ml])) - gated(base), g_ctl=gated(pd.concat([base, bx])) - gated(base)))
    d = pd.DataFrame(rows); d.to_csv(f'data/processed/engines/mol1_a8_independence_seed{seed}.csv', index=False)
    print(f'--- Boltz draw seed {seed} ---')
    for a, bb, nm in (('m', 'p', 'Mol-1 vs Protenix-v2'), ('b', 'm', 'Boltz vs Mol-1'), ('b', 'p', 'Boltz vs Protenix-v2')):
        for k in ('mean', 'or'):
            r = spearmanr(d[f'{a}_{k}'], d[f'{bb}_{k}']); print(f'(a/b) {nm} {k}: rho {r.correlation:.3f} p={r.pvalue:.3g}')
    diff = d.g_m - d.g_ctl
    print(f'(c) PB-gated gain adding Mol-1 to Boltz+Protenix {d.g_m.mean():+.4f} CI {ci(d.g_m)} | adding extra Boltz {d.g_ctl.mean():+.4f} CI {ci(d.g_ctl)} | diff {diff.mean():+.4f} CI {ci(diff)}')
