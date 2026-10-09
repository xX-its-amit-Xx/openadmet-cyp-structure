"""Score ANY engine's samples against the validation crystals (PREREG_engine_bakeoff.md metrics M1/M3 and geometry).
    python scripts/engines/score_engine.py --engine opendde --dir <dir with <ligand>/sample_k.cif> --out data/processed/engines/opendde/pilot_scores.csv
Per sample: LDDT-PLI and BiSyRMSD (repo scorer, atom mapping by RDKit via best_ligand_mapping), PoseBusters dock status via submission_audit._pb_one,
Fe-nearest-N, SG-Fe. Never run on the 20 test ligands (no truth). Resumable: samples already in --out are skipped.
"""
import argparse, sys, json
from pathlib import Path
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts" / "submit"))
from cypstruct import pose as P
import gemmi, submission_audit as SA
from posebusters import PoseBusters
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
ap = argparse.ArgumentParser(); ap.add_argument("--engine", required=True); ap.add_argument("--dir", required=True); ap.add_argument("--out", required=True); a = ap.parse_args()
val = pd.read_csv(ROOT / "data/processed/validation_ligands.csv").set_index("id"); pb = PoseBusters(config="dock")
done = pd.read_csv(a.out) if Path(a.out).exists() else pd.DataFrame(); seen = set(zip(done.get("ligand", []), done.get("sample", [])))
rows = done.to_dict("records")
for ld in sorted(p for p in Path(a.dir).iterdir() if p.is_dir()):
    L = ld.name
    if L not in val.index: continue
    smiles, pdb = val.loc[L, "smiles"], val.loc[L, "pdb"]
    cif = ROOT / "data/reference/rcsb" / f"{pdb.upper()}.cif"; st = gemmi.read_structure(str(cif)); st.setup_entities()
    chain = next(c.name for c in st[0] if any(r.name.strip().upper() == L for r in c))
    ref = P.load_structure(cif, ligand_code=L, assembly_chain=chain)
    for f in sorted(ld.glob("sample_*.cif")):
        if (L, f.name) in seen: continue
        rec = {"engine": a.engine, "ligand": L, "sample": f.name, "cls": val.loc[L, "cls"], "pdb": pdb}
        try:
            m = P.load_structure(f)
            if m.fe is not None and len(m.lig_xyz):
                el = np.array(m.lig_elem); dd = np.linalg.norm(m.lig_xyz - m.fe, axis=1)
                rec["fe_nearest_N"] = float(dd[el == "N"].min()) if (el == "N").any() else np.nan; rec["fe_nearest_any"] = float(dd.min())
            if m.fe is not None and m.axial_sg is not None: rec["sg_fe"] = float(np.linalg.norm(m.fe - m.axial_sg))
            perm = P.best_ligand_mapping(smiles, m, ref)
            rec["lddt_pli"] = float(P.lddt_pli(m, ref, lig_perm=perm)); rec["bisy_rmsd"] = float(P.bisy_rmsd(m, ref, lig_perm=perm))
            s2 = gemmi.read_structure(str(f)); s2.setup_entities()
            for ch in s2[0]:
                for r in ch:
                    if r.name.upper() == m.lig_name.upper(): r.name = "LIG"
            tmp = f.with_suffix(".pb.pdb"); s2.write_pdb(str(tmp)); r_pb = SA._pb_one(pb, tmp, smiles); tmp.unlink()
            rec["pb_status"] = r_pb.get("status"); rec["pb_n_failed"] = r_pb.get("n_failed"); rec["pb_failed"] = r_pb.get("failed")
        except Exception as ex:
            rec["error"] = f"{type(ex).__name__}: {ex}"[:200]
        rows.append(rec)
    pd.DataFrame(rows).to_csv(a.out, index=False); print(L, "scored", flush=True)
pd.DataFrame(rows).to_csv(a.out, index=False)
