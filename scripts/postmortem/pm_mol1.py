"""Score Mol-1 poses (out_test20, 10 per ligand) against the released truth, same readings as pm_pool.py. No PoseBusters (per prereg: Mol-1 not gated; reported ungated).
Output: C:/Temp/cyp_structure/pm/mol1_scores.csv.  python -P scripts/postmortem/pm_mol1.py"""
import sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).parent)); sys.path.insert(0, str(Path(__file__).parents[1] / "submit"))
from pm_core import *
import pandas as pd
from concurrent.futures import ProcessPoolExecutor
from build_submission import to_submission_pdb
M1 = Path("C:/Temp/cyp_structure/mol1_test20"); PDBDIR = Path("C:/Temp/cyp_structure/pm/mol1_pdb")
def work(oc):
    copies = load_truth(oc); rows = []
    for cif in sorted((M1 / oc).glob("sample_*.cif")):
        pdb = PDBDIR / oc / f"{cif.stem}.pdb"
        try:
            to_submission_pdb(cif, pdb, heme="keep"); mdl = P.load_structure(pdb, ligand_code="LIG"); sc = score_pose_all(mdl, copies)
        except Exception as ex:
            rows.append(dict(id=oc, engine="mol1", pose=cif.stem, error=f"{type(ex).__name__}: {ex}"[:150])); continue
        for cn, d in sc.items(): rows.append(dict(id=oc, engine="mol1", pose=cif.stem, copy=cn, **d))
    return rows
if __name__ == "__main__":
    allrows = []
    with ProcessPoolExecutor(4) as ex:
        for oc, r in zip(IDS, ex.map(work, IDS)): allrows += r; print(oc, len(r), flush=True)
    pd.DataFrame(allrows).to_csv("C:/Temp/cyp_structure/pm/mol1_scores.csv", index=False); print("done", len(allrows))
