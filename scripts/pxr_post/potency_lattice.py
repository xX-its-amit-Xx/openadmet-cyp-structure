"""Lattice/packing contacts of each deposited ligand copy, recomputed ATOM-wise (gt_survey's centroid-radius counts were all exactly 0, which is a too-clean number, so this is an independent check).
A ligand atom 'touches a symmetry mate' if a protein atom of a crystallographic image (image_idx != 0) is within 4.0 A; 'touches the other chain' if a protein atom of the other AU chain is within 4.0 A.
Output data/processed/pxr_post/potency_lattice.csv."""
from potency_common import *
import gemmi
D = master(); rows = []
for sid in D.sid:
    st = gemmi.read_structure(str(SCR / "gt" / f"{sid}.pdb")); st.setup_entities(); md = st[0]
    ns = gemmi.NeighborSearch(md, st.cell, 6).populate(); rec = dict(sid=sid, cell_ok=bool(st.cell.volume > 0))
    for ch in md:
        for r in ch:
            if r.name != "LIG": continue
            sym = oth = tot = 0
            for a in r:
                if a.element.name == "H": continue
                tot += 1; s = o = False
                for m in ns.find_atoms(a.pos, "\0", radius=4.0):
                    cra = m.to_cra(md)
                    if cra.residue.name in ("LIG", "HOH"): continue
                    if m.image_idx != 0: s = True
                    elif cra.chain.name != ch.name: o = True
                sym += s; oth += o
            if f"sym_{ch.name}" not in rec: rec[f"sym_{ch.name}"] = sym / tot; rec[f"oth_{ch.name}"] = oth / tot
    rows.append(rec)
o = pd.DataFrame(rows); o.to_csv(OUT / "potency_lattice.csv", index=False)
o["tier"] = D.tier.values; print(o.cell_ok.mean()); print(o.groupby("tier")[["sym_A", "oth_A", "sym_B", "oth_B"]].agg(["mean", lambda x: (x > 0).mean()]))
