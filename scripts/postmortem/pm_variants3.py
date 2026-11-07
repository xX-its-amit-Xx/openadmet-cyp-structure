"""Probe: truth files carry hydrogens (cryo-EM/PHENIX). If the portal keeps reference H atoms in the LDDT-PLI environment, a heavy-atom-only model
loses every contact to them. Also reports the 10-compound 'live' subset used for the live leaderboard."""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent))
from pm_core import *
import pandas as pd
LIVE = ["OCNT-2312554","OCNT-2313038","OCNT-2313300","OCNT-2313397","OCNT-2313429","OCNT-2395328","OCNT-2395415","OCNT-2395457","OCNT-2395503","OCNT-2395712"]
rows = []
for oc in IDS:
    copies = load_truth(oc); mdl = P.load_structure(SUB / f"{oc}.pdb", ligand_code="LIG")
    st = gemmi.read_structure(str(TRUTH / f"{oc}.pdb")); st.remove_alternative_conformations()
    nH = sum(1 for ch in st[0] for r in ch for a in r if a.element.name == "H")
    # full-atom reference env incl. hydrogens, per chain
    best = {}
    for tc in copies:
        ch = st[0][tc.chain]
        env = [(r.seqid.num, a.name.strip(), [a.pos.x, a.pos.y, a.pos.z], a.element.name == "H") for r in ch
               if gemmi.find_tabulated_residue(r.name) and gemmi.find_tabulated_residue(r.name).is_amino_acid() for a in r]
        exyz = np.array([e[2] for e in env]); isH = np.array([e[3] for e in env])
        mi = {(r, a): i for i, (_c, r, a) in enumerate(mdl.prot_key)}
        perm = P.best_ligand_mapping("", mdl, tc.cx)
        lr = tc.cx.lig_xyz[perm]; lm = mdl.lig_xyz[:len(perm)]
        d = np.linalg.norm(lr[:, None] - exyz[None], axis=2); mask = d < 6.0
        out = {}
        for mode in ("heavy_only", "H_penalised"):
            cnt = np.zeros(4); tot = 0
            for j, (r, a, _x, h) in enumerate(env):
                sel = mask[:, j]
                if not sel.any(): continue
                if h and mode == "heavy_only": continue
                k = (r, a)
                if k not in mi: tot += sel.sum() if h else 0; continue
                dm = np.linalg.norm(lm[sel] - mdl.prot_xyz[mi[k]], axis=1); dd = np.abs(dm - d[sel, j])
                for t, th in enumerate((0.5, 1, 2, 4)): cnt[t] += (dd < th).sum()
                tot += sel.sum()
            out[mode] = float((cnt / tot).mean())
        for m, v in out.items(): best[m] = max(best.get(m, -1), v)
    rec = dict(id=oc, n_H_in_truth=nH, **best); rows.append(rec); print(rec, flush=True)
d = pd.DataFrame(rows).set_index("id")
for c in ["heavy_only", "H_penalised"]:
    v = d[c]; l = v.loc[LIVE]
    print(c, "all20 mean %.4f SE %.4f | live10 mean %.4f SE %.4f" % (v.mean(), v.std(ddof=1) / 20 ** .5, l.mean(), l.std(ddof=0) / 10 ** .5))
d.to_csv("D:/cyp_scratch/pm/validity_variants3.csv")
