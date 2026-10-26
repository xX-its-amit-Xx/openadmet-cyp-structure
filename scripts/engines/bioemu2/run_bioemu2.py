#!/usr/bin/env python
"""BioEmu 2 (bioemu2 0.1.0rc0, checkpoint bioemu2-preview) runner for CYP3A4 + HEM(bonded Cys442 SG - FE) + ligand.

Runs ON EXPLORER inside /scratch/shenoy.am/engines/bioemu2/venv. PREREG A4: sample-equilibrium mode, edm sampler (unsteered),
default physicality filter (high_quality; it only REPORTS, frames are never dropped), NO contact conditioning.

    python run_bioemu2.py --ligands lig.json --num-samples 10 --out OUT

lig.json = {ligand_id: smiles}. Per ligand: OUT/<id>/sample_<k>.cif (k=0..N-1), OUT/<id>/physicality.json, OUT/<id>/manifest.json.
The ONLY deviation from the CLI: the staged 6,979-sequence CYP3A4 A3M is passed as the MSA (the CLI offers no MSA path and
would call api.colabfold.com, which GPU nodes cannot reach). This is the same MSA every other bake-off arm used.
Resumable: a ligand whose sample_{N-1}.cif exists is skipped.
"""
import argparse, json, os, sys, time
from pathlib import Path

BE = Path(os.environ.get("BE", "/scratch/shenoy.am/engines/bioemu2"))
FASTA = BE / "data" / "cyp_sequences.fasta"
A3M = BE / "data" / "cyp3a4.a3m"
CYS = 442


def read_cyp3a4(fasta):
    for r in fasta.read_text().split(">")[1:]:
        head, *body = r.splitlines()
        if head.startswith("cyp3a4|"):
            return "".join(body).strip()
    raise SystemExit("cyp3a4 record not found")


def build_system(seq, smiles, bond=True):
    from bioemu2 import System
    d = {"entities": [
        {"entity_type": "protein", "sequence": seq, "asym_ids": "A"},
        {"entity_type": "ligand", "ccd_code": "HEM", "asym_ids": "B"},
        {"entity_type": "ligand", "smiles": smiles, "asym_ids": "C"},
    ]}
    if bond:
        d["bonds"] = [{"atom1": {"name": "SG", "res_name": "CYS", "res_id": CYS, "asym_id": "A"},
                       "atom2": {"name": "FE", "res_name": "HEM", "res_id": 1, "asym_id": "B"}}]
    return System.model_validate(d)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ligands", required=True); ap.add_argument("--num-samples", type=int, default=10)
    ap.add_argument("--out", required=True); ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--no-bond", action="store_true"); ap.add_argument("--batch-size", type=int, default=None)
    ap.add_argument("--mode", choices=["equilibrium", "structure"], default="equilibrium")  # A5 arm S: structure = predict-structure
    ap.add_argument("--contacts", default=None, help="A5 arm C: JSON {ligand: ligand_atom_name}; one contact HEM FE <-> that atom, max 6 A")
    a = ap.parse_args()
    import bioemu2.sampling as S
    from bioemu2 import load_model
    from bioemu2.msa.alignment import get_msa as _real_get_msa
    seq = read_cyp3a4(FASTA); assert seq[CYS - 1] == "C"
    S.get_msa = lambda system, *aa, **kk: _real_get_msa(system, source=A3M)  # staged MSA, no network
    model = load_model()
    contacts_map = json.load(open(a.contacts)) if a.contacts else {}
    fn = S.predict_structure if a.mode == "structure" else S.sample_equilibrium
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    for lig, smi in json.load(open(a.ligands)).items():
        d = out / lig
        if (d / f"sample_{a.num_samples - 1}.cif").exists():
            print(lig, "done, skip", flush=True); continue
        d.mkdir(parents=True, exist_ok=True); t0 = time.time()
        try:
            system = build_system(seq, smi, bond=not a.no_bond)
            contacts = None
            if a.contacts:
                from bioemu2 import Contact
                contacts = [Contact.model_validate({"token1": {"asym_id": "B", "atom_name": "FE"}, "token2": {"asym_id": "C", "atom_name": contacts_map[lig]}, "max_distance": 6.0})]
                system.validate_contacts(contacts)
            traj = fn(system, model=model, contacts=contacts, num_samples=a.num_samples, batch_size=a.batch_size,
                                        sampler="edm", seed=a.seed, output_dir=d / "_raw", physicality_mode="high_quality", progress=False)
            keep = all(c.chain_id for c in traj.topology.chains)
            for k in range(traj.n_frames):
                traj[k].save_cif(str(d / f"sample_{k}.cif"), keepIds=keep)
            import shutil; shutil.copy(d / "_raw" / "physicality.json", d / "physicality.json")
            (d / "manifest.json").write_text(json.dumps({"ligand": lig, "smiles": smi, "n": traj.n_frames, "seed": a.seed, "bond": not a.no_bond,
                                                          "checkpoint": "bioemu2-preview", "wall_s": time.time() - t0, "mode": a.mode, "contact_atom": contacts_map.get(lig), "sampler": "edm"}))
            print(lig, "ok", traj.n_frames, f"{time.time() - t0:.0f}s", flush=True)
        except Exception as ex:  # keep going; report at the end
            import traceback; traceback.print_exc()
            (d / "error.txt").write_text(f"{type(ex).__name__}: {ex}")
            print(lig, "FAILED", type(ex).__name__, flush=True)


if __name__ == "__main__":
    main()
