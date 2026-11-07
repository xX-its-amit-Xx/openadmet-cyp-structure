"""Probe: do neighbours from the OTHER trimer chains (absent in a monomer model) explain the gap?"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from pm_core import *
import pandas as pd
rows = []
for oc in IDS:
    copies = load_truth(oc); mdl = P.load_structure(SUB / f"{oc}.pdb", ligand_code="LIG")
    full = P.load_structure(TRUTH / f"{oc}.pdb", ligand_code="LIG")   # all chains
    fxyz = full.prot_xyz; fkey = full.prot_key
    mi = {(r, a): i for i, (_c, r, a) in enumerate(mdl.prot_key)}
    rec = dict(id=oc); best_pen = -1; best_nopen = -1; frac_other = None
    for tc in copies:
        perm = P.best_ligand_mapping("", mdl, tc.cx)
        lr = tc.cx.lig_xyz[perm]; lm = mdl.lig_xyz[:len(perm)]
        d = np.linalg.norm(lr[:, None] - fxyz[None], axis=2); mask = d < 6.0
        cnt = np.zeros(4); tot = 0; tot_other = 0; tot_all = 0
        for j, (c, r, a) in enumerate(fkey):
            sel = mask[:, j]
            if not sel.any(): continue
            tot_all += sel.sum()
            if c != tc.chain: tot_other += sel.sum(); tot += sel.sum(); continue   # missing in monomer model -> not preserved
            k = (r, a)
            if k not in mi: continue
            dm = np.linalg.norm(lm[sel] - mdl.prot_xyz[mi[k]], axis=1); dd = np.abs(dm - d[sel, j])
            for t, th in enumerate((0.5, 1, 2, 4)): cnt[t] += (dd < th).sum()
            tot += sel.sum()
        s = float((cnt / tot).mean())
        if s > best_pen: best_pen = s; frac_other = tot_other / tot_all
    rec.update(with_other_chain_penalty=best_pen, frac_contacts_other_chain=frac_other); rows.append(rec); print(rec, flush=True)
d = pd.DataFrame(rows); print(d.with_other_chain_penalty.mean(), d.with_other_chain_penalty.std(ddof=1) / 20 ** .5)
d.to_csv("D:/cyp_scratch/pm/validity_variants2.csv", index=False)
