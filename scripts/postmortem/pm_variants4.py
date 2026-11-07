"""Probe: OpenStructure's `lddt_pli_add_mdl_contacts` option (penalise model-only contacts) and residue-level binding-site environment."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from pm_core import *
import pandas as pd
LIVE = ["OCNT-2312554","OCNT-2313038","OCNT-2313300","OCNT-2313397","OCNT-2313429","OCNT-2395328","OCNT-2395415","OCNT-2395457","OCNT-2395503","OCNT-2395712"]
def lddt_var(model, ref, perm, radius=6.0, add_mdl=False, resid_env=False, thr=(0.5,1,2,4), env_r=6.0):
    ri = {(r, a): i for i, (_c, r, a) in enumerate(ref.prot_key)}; mi = {(r, a): i for i, (_c, r, a) in enumerate(model.prot_key)}
    shared = sorted(set(ri) & set(mi)); R = np.array([ri[k] for k in shared]); M = np.array([mi[k] for k in shared])
    rxyz = ref.prot_xyz[R]; mxyz = model.prot_xyz[M]; resn = np.array([k[0] for k in shared])
    lr = ref.lig_xyz[perm]; lm = model.lig_xyz[:len(perm)]
    dr = np.linalg.norm(lr[:, None] - rxyz[None], axis=2); dm = np.linalg.norm(lm[:, None] - mxyz[None], axis=2)
    mask = dr < radius
    if resid_env:
        envcol = np.isin(resn, list(set(resn[(dr < env_r).any(0)])))      # reference binding-site residues (any atom within radius)
    if add_mdl:
        extra = (dm < radius)
        if resid_env: extra &= envcol[None]
        mask = mask | extra
    diff = np.abs(dm[mask] - dr[mask])
    return float(np.mean([(diff < t).mean() for t in thr]))
rows = []
for oc in IDS:
    copies = load_truth(oc); mdl = P.load_structure(SUB / f"{oc}.pdb", ligand_code="LIG"); rec = dict(id=oc)
    for name, kw in [("base", {}), ("add_mdl", dict(add_mdl=True)), ("add_mdl_siteresidues", dict(add_mdl=True, resid_env=True)), ("env8", dict(add_mdl=True, resid_env=True, env_r=8.0)), ("env10", dict(add_mdl=True, resid_env=True, env_r=10.0)), ("env4", dict(add_mdl=True, resid_env=True, env_r=4.0))]:
        rec[name] = max(lddt_var(mdl, tc.cx, P.best_ligand_mapping("", mdl, tc.cx), **kw) for tc in copies)
    rows.append(rec)
d = pd.DataFrame(rows).set_index("id")
for c in d.columns:
    print(c, "all20 %.4f | live10 %.4f SE %.4f" % (d[c].mean(), d.loc[LIVE, c].mean(), d.loc[LIVE, c].std(ddof=0) / 10 ** .5))
d.to_csv("D:/cyp_scratch/pm/validity_variants4.csv")
