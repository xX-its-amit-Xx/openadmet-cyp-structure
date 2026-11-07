"""Score the whole drop pool (400 Boltz-2 poses) and the Protenix / Protenix-v2 reference poses against every truth copy,
under both LDDT-PLI readings, with PoseBusters status per Boltz pose. One worker per ligand.
Output: D:/cyp_scratch/pm/pool_scores.csv (one row per pose x truth copy).  python -P scripts/postmortem/pm_pool.py"""
import sys, json
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent)); sys.path.insert(0, str(Path(__file__).parents[1] / "submit"))
from pm_core import *
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
from build_submission import to_submission_pdb
OPD = ROOT / "data/processed/openprotein/drop"
SMI = pd.read_csv(ROOT / "data/processed/test_ligands.csv").set_index("id").smiles.to_dict()
PDBDIR = Path("D:/cyp_scratch/pm/pool_pdb")

def work(oc):
    from posebusters import PoseBusters
    sys.path.insert(0, str(Path(__file__).parents[1] / "submit"))
    from submission_audit import _pb_one
    from rdkit import RDLogger; RDLogger.DisableLog("rdApp.*")
    pb = PoseBusters(config="dock")
    copies = load_truth(oc); rows = []
    jobs = [("boltz2", p.stem, p) for p in sorted(POOL.glob(f"{oc}__s101_m*.cif"))]
    for eng in ("protenix", "protenix_v2"):
        jobs += [(eng, p.stem, p) for p in sorted((OPD / eng).glob(f"{oc}__r*.cif"))]
    for eng, name, cif in jobs:
        pdb = PDBDIR / oc / f"{eng}__{name}.pdb"
        try:
            to_submission_pdb(cif, pdb, heme="keep")
            mdl = P.load_structure(pdb, ligand_code="LIG")
            pbr = _pb_one(pb, pdb, SMI[oc]) if eng == "boltz2" else {}
            sc = score_pose_all(mdl, copies)
        except Exception as ex:
            rows.append(dict(id=oc, engine=eng, pose=name, error=f"{type(ex).__name__}: {ex}"[:150])); continue
        for cn, d in sc.items():
            rows.append(dict(id=oc, engine=eng, pose=name, copy=cn, **d, pb_status=pbr.get("status", ""), pb_failed=pbr.get("failed", "")))
    return rows

if __name__ == "__main__":
    allrows = []
    with ProcessPoolExecutor(14) as ex:
        for oc, r in zip(IDS, ex.map(work, IDS)):
            allrows += r; print(oc, len(r), flush=True)
    pd.DataFrame(allrows).to_csv("D:/cyp_scratch/pm/pool_scores.csv", index=False)
    print("done", len(allrows))
