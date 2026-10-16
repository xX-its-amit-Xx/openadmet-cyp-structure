"""A3 / A2b decision metrics on seen vs unseen validation ligands (PREREG_engine_bakeoff.md A1/A3).
python scripts/engines/a3_metrics.py ENGINE_SCORES.csv [more.csv] [--cutoff 2023-06-01] [--tag name]
Boltz(10): seed 7, ligands in sorted order, 10 of 20 samples drawn by sample id; Boltz M3 from engines/boltz_pb.csv on the SAME 10."""
import sys, json, numpy as np, pandas as pd
args = [a for a in sys.argv[1:] if not a.startswith('--')]; cutoff = '2023-06-01'; tag = 'engine'
for i, a in enumerate(sys.argv):
    if a == '--cutoff': cutoff = sys.argv[i + 1]; args = [x for x in args if x != cutoff]
    if a == '--tag': tag = sys.argv[i + 1]; args = [x for x in args if x != tag]
e = pd.concat([pd.read_csv(f) for f in args]); rel = pd.read_csv('data/processed/validation_release_dates.csv').set_index('id')
b = pd.read_csv('data/processed/poses_scored_val87b.csv'); b = b[b.arm == 'unsteered'].copy()
pb = pd.read_csv('data/processed/engines/boltz_pb.csv'); pb['sample'] = pb.file.str.replace('input_model_', '').str.replace('.cif', '').astype(int)
b['sample'] = b['sample'].astype(str).str.replace('input_model_', '').astype(int)
b = b.merge(pb[['ligand', 'sample', 'pb_status']], on=['ligand', 'sample'], how='left')
rng = np.random.default_rng(7); rows = []
for l in sorted(set(e.ligand)):
    bl = b[b.ligand == l].sort_values('sample'); pick = rng.choice(len(bl), 10, replace=False); b10 = bl.iloc[pick]
    el = e[e.ligand == l]
    rows.append(dict(ligand=l, unseen=pd.to_datetime(rel.loc[l, 'release']) > pd.Timestamp(cutoff), b_mean=b10.lddt_pli.mean(), b_or=b10.lddt_pli.max(),
                     e_mean=el.lddt_pli.mean(), e_or=el.lddt_pli.max(), union=max(b10.lddt_pli.max(), el.lddt_pli.max()),
                     b_pb=(b10.pb_status == 'pass').mean(), e_pb=(el.pb_status == 'pass').mean()))
d = pd.DataFrame(rows); d.to_csv(f'data/processed/engines/{tag}_a3_per_ligand.csv', index=False)
def ci(x, n=20000):
    x = np.asarray(x); s = np.random.default_rng(1).choice(x, (n, len(x))).mean(1); return np.round(np.percentile(s, [2.5, 97.5]), 4)
for name, s in (('ALL', d), ('UNSEEN', d[d.unseen]), ('SEEN', d[~d.unseen])):
    if len(s) == 0: continue
    dm = s.e_mean - s.b_mean; m6 = s.union - s.b_or
    print(f'[{name}] n={len(s)} M1 eng {s.e_mean.mean():.4f} Boltz {s.b_mean.mean():.4f} diff {dm.mean():+.4f} CI {ci(dm)} | M2 oracle {s.e_or.mean():.4f} vs {s.b_or.mean():.4f} | '
          f'M3 PB eng {s.e_pb.mean():.3f} Boltz {s.b_pb.mean():.3f} | M6 {m6.mean():+.4f} CI {ci(m6)}')
