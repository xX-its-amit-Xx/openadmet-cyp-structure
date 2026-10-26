"""Extract a single-copy CYP3A4 pocket (chain A + its heme + the ligand copy nearest that heme) from a partner-context co-fold, so the UNCHANGED scorer
(scripts/engines/score_engine.py) can score it against the crystal. Heme = the HEM whose Fe is nearest chain A's Cys442 SG; ligand = the ligand copy whose
nearest atom is closest to that Fe. Partner chains are dropped. Writes <out>/<ligand>/sample_<rep*10+s>.cif and a sidecar CSV of what was picked.
python scripts/partners/extract_chainA.py MODE   (reads data/processed/openprotein/p1_MODE/protenix_v2, writes D:/cyp_scratch/p1_MODE)"""
import sys, re, gemmi, numpy as np, pandas as pd
from pathlib import Path
mode = sys.argv[1]; tag = sys.argv[2] if len(sys.argv) > 2 else f"p1_{mode}"
src = Path(f"data/processed/openprotein/{tag}/protenix_v2"); dst = Path(f"D:/cyp_scratch/{tag}"); rows = []
for f in sorted(src.glob("*__r*s*.cif")):
    L, r, s = re.match(r"(.+)__r(\d+)s(\d+)\.cif", f.name).groups()
    st = gemmi.read_structure(str(f)); st.setup_entities(); m = st[0]
    A = next(c for c in m if c.name == "A")
    sg = next((a.pos for res in A if res.seqid.num == 442 for a in res if a.name == "SG"), None)
    hemes = [(c.name, res, next(a for a in res if a.name == "FE")) for c in m for res in c if res.name == "HEM"]
    cands = [(h[2].pos.dist(sg), h) for h in hemes] if sg is not None else []
    if not cands: rows.append(dict(ligand=L, file=f.name, ok=False, why="no SG442 or heme")); continue
    dsg, (hc, hres, hfe) = min(cands, key=lambda x: x[0])
    ligs = [(c.name, res) for c in m for res in c if c.name not in ("A", hc) and res.het_flag == "H" and res.name not in ("HEM", "FMN") and len(res) > 5]
    if not ligs: rows.append(dict(ligand=L, file=f.name, ok=False, why="no ligand")); continue
    best = min(ligs, key=lambda x: min(a.pos.dist(hfe.pos) for a in x[1])); dl = min(a.pos.dist(hfe.pos) for a in best[1])
    new = gemmi.Structure(); new.cell = st.cell; new.spacegroup_hm = st.spacegroup_hm; nm = gemmi.Model("1")
    ca = gemmi.Chain("A"); [ca.add_residue(res) for res in A]; nm.add_chain(ca)
    ch = gemmi.Chain("H"); ch.add_residue(hres); nm.add_chain(ch)
    cl = gemmi.Chain("L"); cl.add_residue(best[1]); nm.add_chain(cl); new.add_model(nm); new.setup_entities()
    d = dst / L; d.mkdir(parents=True, exist_ok=True)
    new.make_mmcif_document().write_file(str(d / f"sample_{int(r)*10+int(s)}.cif"))
    rows.append(dict(ligand=L, file=f.name, ok=True, fe_sg=dsg, lig_fe=dl, lig_chain=best[0], n_lig_copies=len(ligs)))
out = pd.DataFrame(rows); out.to_csv(dst / "_extract.csv", index=False)
print(out.groupby("ok").size().to_dict(), "| Fe-SG<3:", (out.get("fe_sg", pd.Series(dtype=float)) < 3).mean())
