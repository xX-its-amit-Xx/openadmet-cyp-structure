#!/usr/bin/env python
"""Smoke-check OpenDDE poses for ONE ligand (G0J only; never run on pilot ligands).

Run locally after pulling /scratch/shenoy.am/engines/opendde/out/G0J/ to a local dir:
    python smoke_check.py --dir <local>/G0J --ligand G0J --out data/processed/engines/opendde/smoke_G0J.json
Checks per sample: ligand present, heavy-atom count vs SMILES, Fe-nearest-N distance,
Cys442 SG-Fe distance, PoseBusters(dock) pass/fail, LDDT-PLI + BiSyRMSD vs the crystal (smoke only).
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(ROOT / "src"))
from cypstruct import pose as P  # noqa: E402


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", required=True)
    ap.add_argument("--ligand", default="G0J")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()
    if a.ligand != "G0J":
        raise SystemExit("smoke check is restricted to G0J (pilot ligands must not be scored here)")

    import gemmi
    from posebusters import PoseBusters
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")

    lig = pd.read_csv(ROOT / "data/processed/validation_ligands.csv")
    row = lig[lig.id == a.ligand].iloc[0]
    smiles, pdb = row.smiles, row.pdb
    tmpl = Chem.MolFromSmiles(smiles)
    n_heavy = tmpl.GetNumHeavyAtoms()

    cif = ROOT / "data/reference/rcsb" / f"{pdb.upper()}.cif"
    st = gemmi.read_structure(str(cif))
    st.setup_entities()
    chain = next(c.name for c in st[0] if any(r.name.strip().upper() == a.ligand for r in c))
    ref = P.load_structure(cif, ligand_code=a.ligand, assembly_chain=chain)
    fe_ref = ref.fe
    d_ref = None
    if fe_ref is not None and len(ref.lig_xyz):
        el = np.array(ref.lig_elem)
        dd = np.linalg.norm(ref.lig_xyz - fe_ref, axis=1)
        d_ref = float(dd[el == "N"].min()) if (el == "N").any() else None

    pb = PoseBusters(config="dock")
    res = []
    for f in sorted(Path(a.dir).glob("sample_*.cif")):
        rec = {"file": f.name}
        m = P.load_structure(f)
        rec["lig_name"] = m.lig_name
        rec["lig_heavy_atoms"] = int(len(m.lig_xyz))
        rec["expected_heavy_atoms"] = int(n_heavy)
        if m.fe is not None and len(m.lig_xyz):
            el = np.array(m.lig_elem)
            dd = np.linalg.norm(m.lig_xyz - m.fe, axis=1)
            rec["fe_nearest_N"] = float(dd[el == "N"].min()) if (el == "N").any() else None
            rec["fe_nearest_any"] = float(dd.min())
        if m.fe is not None and m.axial_sg is not None:
            rec["sg_fe"] = float(np.linalg.norm(m.fe - m.axial_sg))
        if len(m.lig_xyz):
            perm = P.best_ligand_mapping(smiles, m, ref)
            rec["lddt_pli"] = float(P.lddt_pli(m, ref, lig_perm=perm))
            rec["bisy_rmsd"] = float(P.bisy_rmsd(m, ref, lig_perm=perm))
            # PoseBusters via the submission_audit logic (ligand residue renamed LIG, PDB route)
            try:
                s2 = gemmi.read_structure(str(f))
                s2.setup_entities()
                for ch in s2[0]:
                    for r in ch:
                        if r.name.upper() == m.lig_name.upper():  # OpenDDE writes the ligand residue as lowercase 'l01'
                            r.name = "LIG"
                tmp = Path(a.dir) / (f.stem + "_pb.pdb")
                s2.write_pdb(str(tmp))
                from importlib import import_module  # noqa: F401
                sys.path.insert(0, str(ROOT / "scripts" / "submit"))
                import submission_audit as SA
                rec["posebusters"] = SA._pb_one(pb, tmp, smiles)
                tmp.unlink()
            except Exception as exc:  # noqa: BLE001
                rec["posebusters"] = {"status": f"error {type(exc).__name__}: {exc}"}
        res.append(rec)
    out = {"ligand": a.ligand, "pdb": pdb, "cls": row.cls, "crystal_fe_nearest_N": d_ref,
           "samples": res}
    Path(a.out).write_text(json.dumps(out, indent=1, default=str))
    print(json.dumps(out, indent=1, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
