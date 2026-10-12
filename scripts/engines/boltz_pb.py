"""PoseBusters (dock) status for every Boltz-2 val87b unsteered pose, so engine M3 can be compared to Boltz M3 on the same samples.
    python scripts/engines/boltz_pb.py D:/cyp_scratch/val87b_unsteered data/processed/engines/boltz_pb.csv [nproc]
Sample id = N in input_model_N.cif (matches poses_scored_val87b.csv 'sample'). Resumable."""
import sys, re, os
from pathlib import Path
from multiprocessing import Pool
import numpy as np, pandas as pd
ROOT = Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src")); sys.path.insert(0, str(ROOT / "scripts" / "submit"))
import gemmi, submission_audit as SA
from cypstruct import pose as P
from rdkit import RDLogger; RDLogger.DisableLog("rdApp.*")
val = pd.read_csv(ROOT / "data/processed/validation_ligands.csv").set_index("id")
def work(job):
    from posebusters import PoseBusters
    L, f = job
    pb = PoseBusters(config="dock"); rec = {"ligand": L, "file": f.name}
    try:
        m = P.load_structure(f); s2 = gemmi.read_structure(str(f)); s2.setup_entities()
        for ch in s2[0]:
            for r in ch:
                if r.name.upper() == m.lig_name.upper(): r.name = "LIG"
        tmp = Path(os.environ.get("TEMP", "/tmp")) / f"pb_{L}_{f.stem}.pdb"; s2.write_pdb(str(tmp))
        r = SA._pb_one(pb, tmp, val.loc[L, "smiles"]); tmp.unlink()
        rec.update(pb_status=r.get("status"), pb_n_failed=r.get("n_failed"))
    except Exception as ex:
        rec["error"] = f"{type(ex).__name__}: {ex}"[:150]
    return rec
if __name__ == "__main__":
    root, out = Path(sys.argv[1]), Path(sys.argv[2]); npr = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    done = pd.read_csv(out) if out.exists() else pd.DataFrame(columns=["ligand", "file"])
    seen = set(zip(done.ligand, done.file))
    jobs = [(d.name.split("__")[0], f) for d in sorted(root.iterdir()) if d.is_dir() for f in sorted(d.glob("input_model_*.cif")) if (d.name.split("__")[0], f.name) not in seen]
    print(len(jobs), "to do", flush=True); rows = done.to_dict("records")
    with Pool(npr) as p:
        for i, r in enumerate(p.imap_unordered(work, jobs, chunksize=4)):
            rows.append(r)
            if i % 100 == 0: pd.DataFrame(rows).to_csv(out, index=False); print(i, flush=True)
    pd.DataFrame(rows).to_csv(out, index=False); print("done", len(rows))
