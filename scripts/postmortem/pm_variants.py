"""Metric-variant probe for the validity check: which reading of OpenStructure LDDT-PLI reproduces the board's 0.4326?"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from pm_core import *
import pandas as pd

def env_arrays(cx, include_heme):
    xyz = cx.prot_xyz; keys = [(r, a) for (_c, r, a) in cx.prot_key]
    if include_heme and len(cx.heme_xyz):
        xyz = np.vstack([xyz, cx.heme_xyz]); keys = keys + [(9999, a) for a in cx.heme_atom]
    return xyz, keys

def lddt(model, ref, perm, include_heme, radius=6.0, thr=(0.5, 1, 2, 4), missing_penalty=False):
    rx, rk = env_arrays(ref, include_heme); mx, mk = env_arrays(model, include_heme)
    ri = {k: i for i, k in enumerate(rk)}; mi = {k: i for i, k in enumerate(mk)}
    lr = ref.lig_xyz[perm]; lm = model.lig_xyz[:len(perm)]
    dref = np.linalg.norm(lr[:, None] - rx[None], axis=2)
    mask = dref < radius
    out = []
    # per ref env atom: model counterpart (or missing)
    cnt = np.zeros(len(thr)); tot = 0
    for j, k in enumerate(rk):
        sel = mask[:, j]
        if not sel.any(): continue
        if k not in mi:
            if missing_penalty: tot += sel.sum()
            continue
        dm = np.linalg.norm(lm[sel] - mx[mi[k]], axis=1); dd = np.abs(dm - dref[sel, j])
        for t, th in enumerate(thr): cnt[t] += (dd < th).sum()
        tot += sel.sum()
    return float((cnt / tot).mean())

rows = []
for oc in IDS:
    copies = load_truth(oc); mdl = P.load_structure(SUB / f"{oc}.pdb", ligand_code="LIG")
    rec = dict(id=oc)
    for name, kw in [("prot", dict(include_heme=False)), ("prot_heme", dict(include_heme=True))]:
        best = -1
        for tc in copies:
            perm = P.best_ligand_mapping("", mdl, tc.cx)
            best = max(best, lddt(mdl, tc.cx, perm, **kw))
        rec[name] = best
    rows.append(rec); print(rec, flush=True)
d = pd.DataFrame(rows)
for c in ["prot", "prot_heme"]: print(c, d[c].mean(), d[c].std(ddof=1) / 20 ** .5)
d.to_csv("D:/cyp_scratch/pm/validity_variants.csv", index=False)
