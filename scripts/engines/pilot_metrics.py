"""Pilot metrics M1,M2,M4,M5,M6 (+PB rate M3 for the engine) vs the Boltz-2 val87b_unsteered pool.
Usage: pilot_metrics.py ENGINE_SCORES.csv [more.csv ...]  (M7 selector value is computed separately)."""
import sys, json, numpy as np, pandas as pd
from scipy.stats import spearmanr
pil = json.load(open('data/processed/engine_bakeoff_pilot_set.json'))['pilot_ligands']
pil = [p if isinstance(p, str) else p.get('ligand', p.get('id')) for p in pil]
b = pd.read_csv('data/processed/poses_scored_val87b.csv'); b = b[b.arm == 'unsteered']
e = pd.concat([pd.read_csv(f) for f in sys.argv[1:]])
lig = [l for l in pil if l in set(e.ligand)]
rng = np.random.default_rng(7)
rows = []
for l in lig:
    bl = b[b.ligand == l].lddt_pli.values; el = e[e.ligand == l].lddt_pli.values
    b10 = rng.choice(bl, 10, replace=False) if len(bl) >= 10 else bl
    rows.append(dict(ligand=l, b_mean=b10.mean(), b_mean20=bl.mean(), b_or=b10.max(), e_mean=el.mean(), e_or=el.max(),
                     union_or=max(b10.max(), el.max()), e_pb=(e[e.ligand == l].pb_status == 'pass').mean()))
d = pd.DataFrame(rows)
def ci(x, n=20000):
    s = np.random.default_rng(1).choice(x, (n, len(x))).mean(1); return np.percentile(s, [2.5, 97.5])
print(f'n ligands = {len(d)}')
print(f'M1 engine {d.e_mean.mean():.4f}  Boltz(10) {d.b_mean.mean():.4f}  Boltz(20) {d.b_mean20.mean():.4f}  diff {np.round((d.e_mean-d.b_mean).mean(),4)} CI {np.round(ci((d.e_mean-d.b_mean).values),4)}')
print(f'M2 oracle engine {d.e_or.mean():.4f}  Boltz {d.b_or.mean():.4f}')
print(f'M3 PB pass rate engine {e[e.ligand.isin(lig)].pb_status.eq("pass").mean():.3f}')
print(f'M4 ligands>=0.7: engine {(d.e_or>=.7).mean():.3f} Boltz {(d.b_or>=.7).mean():.3f}')
r = spearmanr(d.e_mean, d.b_mean); print(f'M5 spearman {r.correlation:.3f} p={r.pvalue:.3f}')
print(f'M6 union oracle - Boltz oracle {(d.union_or-d.b_or).mean():.4f} CI {np.round(ci((d.union_or-d.b_or).values),4)}')
d.to_csv('/tmp/pilot_per_ligand.csv', index=False)
