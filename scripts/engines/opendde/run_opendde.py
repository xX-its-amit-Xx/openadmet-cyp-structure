#!/usr/bin/env python
"""OpenDDE co-folding runner for CYP3A4 + HEM(bonded to Cys442 SG via FE) + ligand.

Runs ON EXPLORER inside /scratch/shenoy.am/engines/opendde/venv (see install.sbatch, env.sh).

    python run_opendde.py --ligands lig.json --seeds 101,102 --samples-per-seed 1

lig.json = {ligand_id: smiles}. Per ligand it writes, under --out (default
/scratch/shenoy.am/engines/opendde/out):

    <ligand_id>/sample_<k>.cif     k = 0.. in (seed, native sample rank) order
    <ligand_id>/manifest.json      seed, native scores per sample, wall time, checkpoint id
    <ligand_id>/_raw/              untouched OpenDDE output (job json, summary confidence jsons)

Input facts (docs/infer_json_format.md, checkpoint opendde.pt, package opendde==1.2.0):
  * protein MSA: supplied via proteinChain.unpairedMsaPath (precomputed a3m, NO search);
    run with --use_msa true, --use_template false, --use_rna_msa false.
  * HEM: ligand "CCD_HEM"; ligand: raw SMILES; covalent bond Cys442 SG - HEM FE via covalent_bonds.
  * `n_samples` total = len(seeds) * samples_per_seed.
No ligand-specific information is used (no crystal, no pocket, no donor atom).
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
import time
from pathlib import Path

ODDE = Path(os.environ.get("ODDE", "/scratch/shenoy.am/engines/opendde"))
FASTA = ODDE / "data" / "cyp_sequences.fasta"
MSA = ODDE / "data" / "cyp3a4.a3m"
CKPT = ODDE / "data" / "checkpoint" / "opendde.pt"
CYS_POS = 442  # 1-based; asserted against the sequence below


def read_cyp3a4(fasta: Path) -> str:
    recs = fasta.read_text().split(">")[1:]
    for r in recs:
        head, *body = r.splitlines()
        if head.startswith("cyp3a4|"):
            return "".join(body).strip()
    raise SystemExit("cyp3a4 record not found")


def build_job(name: str, smiles: str, seq: str, msa: Path | None, seeds: list[int],
              bond: bool = True) -> list[dict]:
    assert seq[CYS_POS - 1] == "C", "position 442 is not Cys in this construct"
    chain: dict = {"sequence": seq, "count": 1, "id": ["A"]}
    if msa is not None:
        chain["unpairedMsaPath"] = str(msa)
    job = {
        "name": name,
        "modelSeeds": seeds,
        "sequences": [
            {"proteinChain": chain},
            {"ligand": {"ligand": "CCD_HEM", "count": 1, "id": ["B"]}},
            {"ligand": {"ligand": smiles, "count": 1, "id": ["C"]}},
        ],
    }
    if bond:
        job["covalent_bonds"] = [{
            "entity1": "1", "copy1": 1, "position1": str(CYS_POS), "atom1": "SG",
            "entity2": "2", "copy2": 1, "position2": "1", "atom2": "FE",
        }]
    return [job]


def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ligands", required=True, help="JSON {ligand_id: smiles}")
    ap.add_argument("--seeds", default="101", help="comma-separated model seeds")
    ap.add_argument("--samples-per-seed", type=int, default=1)
    ap.add_argument("--out", default=str(ODDE / "out"))
    ap.add_argument("--no-bond", action="store_true", help="heme unbonded (limitation arm)")
    ap.add_argument("--no-msa", action="store_true")
    ap.add_argument("--steps", type=int, default=200)
    ap.add_argument("--cycles", type=int, default=10)
    ap.add_argument("--dtype", default="bf16")
    ap.add_argument("--extra", default="", help="extra args passed verbatim to `opendde pred`")
    a = ap.parse_args()

    ligs = json.loads(Path(a.ligands).read_text())
    seeds = [int(s) for s in a.seeds.split(",")]
    seq = read_cyp3a4(FASTA)
    ck_sha = os.environ.get("ODDE_CKPT_SHA") or sha256(CKPT)
    out = Path(a.out)
    rc_all = 0
    for lid, smi in ligs.items():
        d = out / lid
        if (d / "manifest.json").exists():
            print(f"[skip] {lid} done", flush=True)
            continue
        raw = d / "_raw"
        if raw.exists():
            shutil.rmtree(raw)
        raw.mkdir(parents=True)
        jpath = raw / f"{lid}.json"
        jpath.write_text(json.dumps(build_job(lid, smi, seq, None if a.no_msa else MSA,
                                              seeds, bond=not a.no_bond), indent=1))
        cmd = ["opendde", "pred", "-i", str(jpath), "-o", str(raw), "-n", "opendde_v1",
               "--load_checkpoint_path", str(CKPT),
               "--seeds", ",".join(map(str, seeds)),
               "--sample", str(a.samples_per_seed),
               "--step", str(a.steps), "--cycle", str(a.cycles),
               "--dtype", a.dtype,
               "--use_msa", "false" if a.no_msa else "true",
               "--use_template", "false", "--use_rna_msa", "false"]
        if a.extra:
            cmd += a.extra.split()
        t0 = time.time()
        r = subprocess.run(cmd)
        wall = time.time() - t0
        if r.returncode != 0:
            print(f"[FAIL] {lid} rc={r.returncode}", file=sys.stderr, flush=True)
            rc_all = 1
            continue
        samples = []
        k = 0
        for s in seeds:
            pdir = raw / lid / f"seed_{s}" / "predictions"
            for cif in sorted(pdir.glob(f"{lid}_sample_*.cif"),
                              key=lambda p: int(p.stem.rsplit("_", 1)[1])):
                rank = cif.stem.rsplit("_", 1)[1]
                summ = pdir / f"{lid}_summary_confidence_sample_{rank}.json"
                shutil.copy(cif, d / f"sample_{k}.cif")
                samples.append({
                    "sample": k, "seed": s, "native_rank_index": int(rank),
                    "scores": json.loads(summ.read_text()) if summ.exists() else None,
                })
                k += 1
        man = {
            "ligand_id": lid, "smiles": smi, "engine": "opendde", "model_name": "opendde_v1",
            "checkpoint": "opendde.pt", "checkpoint_sha256": ck_sha,
            "package": "opendde==1.2.0", "seeds": seeds,
            "samples_per_seed": a.samples_per_seed, "n_samples": k,
            "heme_bonded_cys442_sg_fe": not a.no_bond,
            "msa": None if a.no_msa else str(MSA), "msa_sha256": None if a.no_msa else sha256(MSA),
            "steps": a.steps, "cycles": a.cycles, "dtype": a.dtype,
            "wall_seconds_total": round(wall, 1),
            "wall_seconds_per_sample": round(wall / max(k, 1), 1),
            "samples": samples,
        }
        (d / "manifest.json").write_text(json.dumps(man, indent=1))
        print(f"[ok] {lid}: {k} samples in {wall:.0f}s", flush=True)
    return rc_all


if __name__ == "__main__":
    raise SystemExit(main())
