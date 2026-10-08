#!/usr/bin/env python
"""Sanity checks for OB0 outputs of ONE smoke-test ligand (run on Explorer, in the OB0 venv).

    PYTHONPATH=$OB0/pycode python smoke_check.py --out-dir $OB0/out/G0J \
        --smiles '<smiles>' --crystal 6DA8.cif --crystal-ligand G0J --tag steerOFF

Checks per sample: protein/HEM/ligand present, ligand heavy-atom count and element
formula against the SMILES, Fe-Cys442 SG distance (unbonded heme -> not forced), nearest
ligand donor (N/O/S) to Fe, S-Fe-donor angle, protein-ligand clashes, PoseBusters
(config="dock", the same call as scripts/submit/submission_audit.py::_pb_one), and
LDDT-PLI vs the crystal (SMOKE LIGAND ONLY; never run this on pilot ligands).
Uses the project's own cypstruct.pose code (PYTHONPATH must contain a copy of src/).
"""
from __future__ import annotations

import argparse
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np


def formula_from_smiles(smi: str) -> Counter:
    from rdkit import Chem
    m = Chem.MolFromSmiles(smi)
    return Counter(a.GetSymbol().upper() for a in m.GetAtoms())


def to_lig_pdb(cif: Path, out_pdb: Path):
    """Single-model PDB, query ligand renamed LIG, heme kept (mirrors to_submission_pdb)."""
    import gemmi
    from cypstruct import pose as P
    st = gemmi.read_structure(str(cif))
    st.setup_entities()
    st.remove_hydrogens()
    while len(st) > 1:
        del st[1]
    n_lig = 0
    for chain in st[0]:
        for res in list(chain):
            info = gemmi.find_tabulated_residue(res.name.strip().upper())
            if info and info.is_amino_acid():
                continue
            if P._looks_like_heme(res):
                continue
            res.name = "LIG"
            n_lig += 1
    st.setup_entities()
    st.write_pdb(str(out_pdb))
    return n_lig


def pb_check(pdb: Path, smiles: str) -> dict:
    from posebusters import PoseBusters
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem
    RDLogger.DisableLog("rdApp.*")
    pred = Chem.MolFromPDBFile(str(pdb), removeHs=False, sanitize=False)
    frags = Chem.SplitMolByPDBResidues(pred)
    lig = frags.pop("LIG", None)
    if lig is None:
        return {"status": "no_LIG_fragment"}
    prot = None
    for f in frags.values():
        prot = f if prot is None else Chem.CombineMols(prot, f)
    tmpl = Chem.MolFromSmiles(smiles)
    try:
        lig = AllChem.AssignBondOrdersFromTemplate(tmpl, lig)
    except Exception:
        return {"status": "bond_order_template_failed"}
    try:
        res = PoseBusters(config="dock").bust(mol_pred=lig, mol_true=tmpl, mol_cond=prot)
    except Exception as e:  # noqa: BLE001
        return {"status": f"raised_{type(e).__name__}"}
    b = [c for c in res.columns if res[c].dtype == bool]
    row = res[b].iloc[0]
    failed = sorted(row.index[~row].tolist())
    return {"status": "pass" if not failed else "FAIL", "n_checks": len(b), "failed": failed}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out-dir", type=Path, required=True)
    ap.add_argument("--smiles", required=True)
    ap.add_argument("--crystal", type=Path, required=True)
    ap.add_argument("--crystal-ligand", required=True)
    ap.add_argument("--tag", default="")
    ap.add_argument("--save", type=Path, default=None)
    a = ap.parse_args()

    from cypstruct import pose as P
    ref = P.load_structure(a.crystal, ligand_code=a.crystal_ligand)
    ref_pocket = P.pocket_residues_from_structure(ref, radius=8.0)
    want = formula_from_smiles(a.smiles)
    man = json.loads((a.out_dir / "manifest.json").read_text())
    rows = []
    for s in man["samples"]:
        f = a.out_dir / s["file"]
        cx = P.load_structure(f)
        r: dict = {"file": s["file"], "seed": s["seed"], "diffusion_sample": s["diffusion_sample"],
                   "steering": man["steering"]}
        r["n_protein_atoms"] = int(len(cx.prot_xyz))
        r["heme_present"] = bool(cx.fe is not None)
        r["n_lig_heavy"] = int(len(cx.lig_xyz))
        got = Counter(e.upper() for e in cx.lig_elem)
        r["lig_formula_matches_smiles"] = (got == want)
        r["lig_residue"] = cx.lig_name
        if cx.fe is not None and cx.axial_sg is not None:
            r["fe_sg_A"] = round(float(np.linalg.norm(cx.fe - cx.axial_sg)), 3)
        if cx.fe is not None and len(cx.lig_xyz):
            d = np.linalg.norm(cx.lig_xyz - cx.fe, axis=1)
            don = [i for i, e in enumerate(cx.lig_elem) if e.upper() in ("N", "O", "S")]
            if don:
                j = min(don, key=lambda i: d[i])
                r["fe_nearest_donor_A"] = round(float(d[j]), 3)
                r["fe_nearest_donor_elem"] = cx.lig_elem[j]
                if cx.axial_sg is not None:
                    v1, v2 = cx.axial_sg - cx.fe, cx.lig_xyz[j] - cx.fe
                    cosang = float(v1 @ v2 / (np.linalg.norm(v1) * np.linalg.norm(v2)))
                    r["sg_fe_donor_deg"] = round(float(np.degrees(np.arccos(np.clip(cosang, -1, 1)))), 1)
            r["fe_nearest_any_ligand_atom_A"] = round(float(d.min()), 3)
        if len(cx.lig_xyz):
            dd = np.linalg.norm(cx.lig_xyz[:, None] - cx.prot_xyz[None], axis=2)
            r["min_lig_protein_dist_A"] = round(float(dd.min()), 3)
            r["n_lig_protein_contacts_lt2.2A"] = int((dd < 2.2).sum())
        # crystal comparison (smoke only)
        try:
            perm = P.best_ligand_mapping(a.smiles, cx, ref)
            r["mapping_found"] = perm is not None
            if perm is None:
                perm = np.arange(min(len(cx.lig_xyz), len(ref.lig_xyz)))
            r["lddt_pli"] = round(P.lddt_pli(cx, ref, lig_perm=perm), 4)
            r["bisy_rmsd_A"] = round(P.bisy_rmsd(cx, ref, align_resnums=ref_pocket, lig_perm=perm), 3)
            _al, fit, n = P.align_by_residue(cx, ref)
            r["ca_fit_rmsd_A"] = round(float(fit), 3)
            r["n_ca_shared_with_crystal"] = int(n)
        except Exception as e:  # noqa: BLE001
            r["crystal_compare_error"] = f"{type(e).__name__}: {e}"
        tmp = a.out_dir / f"_pb_{s['file']}.pdb"
        try:
            to_lig_pdb(f, tmp)
            r["posebusters"] = pb_check(tmp, a.smiles)
        except Exception as e:  # noqa: BLE001
            r["posebusters"] = {"status": f"harness_error {type(e).__name__}: {e}"}
        finally:
            tmp.unlink(missing_ok=True)
        r["scores"] = {k: s["scores"].get(k) for k in
                       ("sample_ranking_score", "ptm", "iptm", "avg_plddt", "gpde", "has_clash", "bespoke_iptm")}
        rows.append(r)
        print(json.dumps(r))
    out = a.save or (a.out_dir / f"smoke_check_{a.tag}.json")
    out.write_text(json.dumps({"crystal": str(a.crystal), "crystal_ligand": a.crystal_ligand,
                               "smoke_ligand_only": True, "samples": rows}, indent=1))
    print("wrote", out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
