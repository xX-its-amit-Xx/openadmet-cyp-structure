"""Survey the 184 released PXR crystals: LIG copies per chain, altlocs, other HET groups near the ligand, ligand-site location relative to the consensus pocket,
crystal-contact status, and per-ligand pool/submission scores. Output: data/processed/pxr_post/gt_survey.csv"""
import sys, warnings; warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, gemmi
from pathlib import Path
D = Path("D:/cyp_scratch/pxr_post")
man = pd.read_csv(D / "manifest.csv").drop_duplicates("sid").set_index("sid")
rows = []
for sid in man.index:
    st = gemmi.read_structure(str(D / "gt" / f"{sid}.pdb")); st.setup_entities()
    md = st[0]; ns = gemmi.NeighborSearch(md, st.cell, 6).populate()
    rec = dict(sid=sid, spacegroup=st.spacegroup_hm, cell=str(tuple(round(x, 1) for x in st.cell.parameters[:3])))
    nlig = {}; altl = 0; others = {}
    for ch in md:
        for r in ch:
            if r.name == "LIG":
                nlig[ch.name] = nlig.get(ch.name, 0) + 1
                altl += int(any(a.altloc != "\0" for a in r))
            elif r.het_flag == "H" and r.name not in ("HOH",):
                others[r.name] = others.get(r.name, 0) + 1
    rec.update(lig_A=nlig.get("A", 0), lig_B=nlig.get("B", 0), lig_altloc_atoms=altl, other_het=";".join(f"{k}{v}" for k, v in sorted(others.items())))
    # distance of each ligand to nearest symmetry mate protein atom (crystal contact) and to other chain
    for ch in md:
        for r in ch:
            if r.name == "LIG":
                cen = gemmi.Position(*np.mean([[a.pos.x, a.pos.y, a.pos.z] for a in r], axis=0))
                marks = ns.find_atoms(cen, "\0", radius=8)
                sym = set(); other = set()
                for m in marks:
                    cra = m.to_cra(md)
                    if m.image_idx != 0 and cra.residue.name != "LIG": sym.add((cra.chain.name, cra.residue.seqid.num))
                    elif cra.chain.name != ch.name and cra.residue.name not in ("LIG", "HOH"): other.add((cra.chain.name, cra.residue.seqid.num))
                rec[f"sym_res_{ch.name}"] = len(sym); rec[f"otherchain_res_{ch.name}"] = len(other)
    rows.append(rec)
out = pd.DataFrame(rows).join(man[["population", "series", "mw", "rotb", "heavy"]], on="sid")
out.to_csv(ROOT := "data/processed/pxr_post/gt_survey.csv", index=False)
print(out.spacegroup.value_counts()); print(out[["lig_A", "lig_B"]].value_counts().head(10)); print(out.other_het.value_counts().head(10)); print(out.population.value_counts())
print(out[["sym_res_A", "otherchain_res_A", "sym_res_B", "otherchain_res_B"]].describe())
