"""A4 pre-declared controls (PREREG_engine_bakeoff.md AMENDMENT A4): PoseBusters-gated union oracle of Boltz(10)+engine(10) versus
Boltz(10)+10 EXTRA Boltz samples, at two Boltz draws (seed 7, as a3_metrics.py, and seed 11).
python scripts/engines/a4_controls.py ENGINE_SCORES.csv [--tag bioemu2]
Gated oracle of a pose set = max LDDT-PLI over poses with pb_status == 'pass'; 0 if none pass (the portal zeroes failing poses).
Run from the repo root. Reuses a3_metrics' Boltz sample/PB conventions (10 of 20 by sample id; extra = the other 10)."""
import sys, numpy as np, pandas as pd
args = [a for a in sys.argv[1:] if not a.startswith('--')]; tag = 'engine'
if '--tag' in sys.argv: tag = sys.argv[sys.argv.index('--tag') + 1]; args = [x for x in args if x != tag]
e = pd.concat([pd.read_csv(f) for f in args]); rel = pd.read_csv('data/processed/validation_release_dates.csv').set_index('id')
b = pd.read_csv('data/processed/poses_scored_val87b.csv'); b = b[b.arm == 'unsteered'].copy()
pb = pd.read_csv('data/processed/engines/boltz_pb.csv'); pb['sample'] = pb.file.str.replace('input_model_', '').str.replace('.cif', '').astype(int)
b['sample'] = b['sample'].astype(str).str.replace('input_model_', '').astype(int)
b = b.merge(pb[['ligand', 'sample', 'pb_status']], on=['ligand', 'sample'], how='left')
def gated(df):
    p = df[df.pb_status == 'pass'].lddt_pli; return float(p.max()) if len(p) else 0.0
def ci(x, n=20000):
    x = np.asarray(x); s = np.random.default_rng(1).choice(x, (n, len(x))).mean(1); return np.round(np.percentile(s, [2.5, 97.5]), 4)
ligs = sorted(set(e.ligand))
for seed in (7, 11):
    rng = np.random.default_rng(seed); rows = []
    for l in ligs:
        bl = b[b.ligand == l].sort_values('sample'); idx = rng.choice(len(bl), 10, replace=False)
        b10 = bl.iloc[idx]; bx = bl.drop(bl.index[idx]); el = e[e.ligand == l]
        g_b = gated(b10)
        rows.append(dict(ligand=l, unseen=pd.to_datetime(rel.loc[l, 'release']) > pd.Timestamp('2023-06-01'),
                         raw_eng=max(b10.lddt_pli.max(), el.lddt_pli.max()) - b10.lddt_pli.max(),
                         raw_ctl=max(b10.lddt_pli.max(), bx.lddt_pli.max()) - b10.lddt_pli.max(),
                         g_eng=gated(pd.concat([b10, el])) - g_b, g_ctl=gated(pd.concat([b10, bx])) - g_b,
                         n_pass_eng=int((el.pb_status == 'pass').sum())))
    d = pd.DataFrame(rows); d.to_csv(f'data/processed/engines/{tag}_a4_controls_seed{seed}.csv', index=False)
    print(f'--- Boltz draw seed {seed} ---')
    for name, s in (('ALL', d), ('UNSEEN', d[d.unseen])):
        if len(s) == 0: continue
        diff = s.g_eng - s.g_ctl
        print(f'[{name}] n={len(s)} raw M6 eng {s.raw_eng.mean():+.4f} vs extra-Boltz {s.raw_ctl.mean():+.4f} | PB-gated gain eng {s.g_eng.mean():+.4f} CI {ci(s.g_eng)} '
              f'vs extra-Boltz {s.g_ctl.mean():+.4f} CI {ci(s.g_ctl)} | eng - ctl {diff.mean():+.4f} CI {ci(diff)} | ligands with >=1 PB-pass eng pose {(s.n_pass_eng > 0).sum()}/{len(s)}')
