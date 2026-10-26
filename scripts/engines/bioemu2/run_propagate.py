#!/usr/bin/env python
"""A5 arm R runner (ON EXPLORER, bioemu2 venv): BioEmu 2 `propagate` from existing poses, one endpoint per starting pose.

    python run_propagate.py --inputs IN_DIR --ligands lig.json --lag-ns 1.0 --seeds 1 2 --out OUT

IN_DIR/<lig>/<tag>.cif written by prep_propagate_inputs.py (chains A/B/C, ligand atoms already named as BioEmu names them). Per ligand the System is the A4 one
(CYP3A4 + HEM + SMILES ligand + Cys442 SG - HEM FE bond), the staged 6,979-sequence A3M is the MSA, mode=equilibrium embedding exactly as bioemu2.propagation.propagate does
(embedding computed once per ligand and reused: propagate_with_embeddings with the same `edm` equilibrium sampler). Starting poses are mapped into the System atom order by
bioemu2.trajectory_io.map_cif_atom_order (raises if any atom is missing). Output OUT/seed<S>/<lig>/sample_<tag>.cif (+ physicality.json). Resumable per (seed, ligand).
"""
import argparse, json, os, sys, time
from pathlib import Path
sys.path.insert(0, os.environ.get("BE", "/scratch/shenoy.am/engines/bioemu2"))
from run_bioemu2 import build_system, read_cyp3a4, FASTA, A3M, CYS

ap = argparse.ArgumentParser()
ap.add_argument("--inputs", required=True); ap.add_argument("--ligands", required=True); ap.add_argument("--lag-ns", type=float, required=True)
ap.add_argument("--seeds", type=int, nargs="+", required=True); ap.add_argument("--out", required=True); ap.add_argument("--batch-size", type=int, default=10)
ap.add_argument("--only", nargs="*", default=None)
a = ap.parse_args()
import torch, mdtraj
from bioemu2 import load_model
from bioemu2.msa.alignment import get_msa as _real_get_msa
from bioemu2.sampling import sampler_from_preset, check_physicality, expected_extra_bonds_from_system
from bioemu2.physicality import PhysicalityFilterMode
from bioemu2.propagation import propagate_with_embeddings
from bioemu2.trajectory_io import map_cif_atom_order

seq = read_cyp3a4(FASTA); assert seq[CYS - 1] == "C"
model = load_model(); assert model.supports_propagation
smiles = json.load(open(a.ligands)); inp = Path(a.inputs); out = Path(a.out)
for lig, smi in smiles.items():
    if a.only and lig not in a.only: continue
    cifs = sorted((inp / lig).glob("*.cif"))
    todo = [s for s in a.seeds if not (out / f"seed{s}" / lig / "manifest.json").exists()]
    if not cifs or not todo: print(lig, "skip", flush=True); continue
    t0 = time.time()
    try:
        system = build_system(seq, smi, bond=True)
        x0s = [map_cif_atom_order(system, str(c)) for c in cifs]
        x0 = mdtraj.join(x0s)
        emb = model.embed(system, msa=_real_get_msa(system, source=A3M), mode="equilibrium", contacts=None)
        sampler = sampler_from_preset("edm", mode="equilibrium")
        for s in todo:
            traj = propagate_with_embeddings(system, emb, x0=x0, lag_time_ns=a.lag_ns, model=model, batch_size=a.batch_size, sampler=sampler, seed=s, progress=False)
            d = out / f"seed{s}" / lig; d.mkdir(parents=True, exist_ok=True)
            keep = all(c.chain_id for c in traj.topology.chains)
            for k, c in enumerate(cifs): traj[k].save_cif(str(d / f"sample_{c.stem}.cif"), keepIds=keep)
            rep = check_physicality(traj, PhysicalityFilterMode("high_quality"), expected_extra_bonds=expected_extra_bonds_from_system(system, traj.topology))
            json.dump({"tags": [c.stem for c in cifs], "passed": [bool(x) for x in rep.passed], "reasons": [r for r in rep.reasons]}, open(d / "physicality.json", "w"))
            (d / "manifest.json").write_text(json.dumps({"ligand": lig, "n": len(cifs), "seed": s, "lag_ns": a.lag_ns, "mode": "propagate", "sampler": "edm", "checkpoint": "bioemu2-preview", "wall_s": time.time() - t0}))
        print(lig, "ok", len(cifs), f"{time.time() - t0:.0f}s", flush=True)
    except Exception as ex:
        import traceback; traceback.print_exc()
        (out / f"error_{lig}.txt").parent.mkdir(parents=True, exist_ok=True); (out / f"error_{lig}.txt").write_text(f"{type(ex).__name__}: {ex}")
        print(lig, "FAILED", type(ex).__name__, flush=True)
