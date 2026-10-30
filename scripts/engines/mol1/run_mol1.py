#!/usr/bin/env python
"""Mol-1 (Molence Bio, Protenix derivative) co-folding runner for CYP3A4 + HEM(bonded Cys442 SG - FE) + ligand (PREREG A8).
Runs ON EXPLORER inside /scratch/shenoy.am/engines/mol1/venv, in Slurm only.
    python run_mol1.py --ligands lig.json --seeds 101,...,110 --samples-per-seed 1 --out DIR
lig.json = {ligand_id: smiles}. Per ligand writes DIR/<id>/sample_<k>.cif (k in seed order) and DIR/<id>/manifest.json (written last = skip-if-done marker).
Inputs mirror run_opendde.py: staged 6,979-sequence a3m through proteinChain.unpairedMsaPath, no search, no templates, CCD_HEM, SMILES, covalent bond
SG(442)-FE. No ligand-specific information is used."""
import argparse, hashlib, json, os, shutil, subprocess, sys, time
from pathlib import Path
M1 = Path(os.environ.get("M1", "/scratch/shenoy.am/engines/mol1"))
DATA = Path("/scratch/shenoy.am/engines/opendde/data")
FASTA, MSA = DATA / "cyp_sequences.fasta", DATA / "cyp3a4.a3m"
CKPT = M1 / "data" / "checkpoint" / "mol-1-base.pt"
CYS = 442

def cyp3a4_seq():
    for r in FASTA.read_text().split(">")[1:]:
        head, *body = r.splitlines()
        if head.startswith("cyp3a4|"): return "".join(body).strip()
    raise SystemExit("cyp3a4 record not found")

def sha(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""): h.update(b)
    return h.hexdigest()

def job(name, smi, seq, seeds, bond=True):
    assert seq[CYS - 1] == "C"
    j = {"name": name, "modelSeeds": seeds, "sequences": [
        {"proteinChain": {"sequence": seq, "count": 1, "id": ["A"], "unpairedMsaPath": str(MSA)}},
        {"ligand": {"ligand": "CCD_HEM", "count": 1, "id": ["B"]}},
        {"ligand": {"ligand": smi, "count": 1, "id": ["C"]}}]}
    if bond:
        j["covalent_bonds"] = [{"entity1": "1", "copy1": 1, "position1": str(CYS), "atom1": "SG",
                                "entity2": "2", "copy2": 1, "position2": "1", "atom2": "FE"}]
    return [j]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ligands", required=True); ap.add_argument("--seeds", default="101")
    ap.add_argument("--samples-per-seed", type=int, default=1); ap.add_argument("--out", required=True)
    ap.add_argument("--no-bond", action="store_true"); ap.add_argument("--cycle", type=int, default=20)
    ap.add_argument("--step", type=int, default=200); ap.add_argument("--dtype", default="bf16"); ap.add_argument("--extra", default="")
    a = ap.parse_args()
    ligs = json.loads(Path(a.ligands).read_text()); seeds = [int(s) for s in a.seeds.split(",")]
    seq = cyp3a4_seq(); out = Path(a.out); ck_sha = os.environ.get("M1_CKPT_SHA") or sha(CKPT); msa_sha = sha(MSA); rc_all = 0
    for lid, smi in ligs.items():
        d = out / lid
        if (d / "manifest.json").exists(): print(f"[skip] {lid} done", flush=True); continue
        raw = d / "_raw"
        if raw.exists(): shutil.rmtree(raw)
        raw.mkdir(parents=True); jp = raw / f"{lid}.json"
        jp.write_text(json.dumps(job(lid, smi, seq, seeds, not a.no_bond), indent=1))
        cmd = ["mol", "pred", "-i", str(jp), "-o", str(raw), "--load_checkpoint_path", str(CKPT), "--seeds", ",".join(map(str, seeds)),
               "--sample", str(a.samples_per_seed), "--step", str(a.step), "--cycle", str(a.cycle), "--dtype", a.dtype,
               "--use_msa", "true", "--use_template", "false", "--use_rna_msa", "false"]
        if a.extra: cmd += a.extra.split()
        t0 = time.time(); r = subprocess.run(cmd); wall = time.time() - t0
        if r.returncode != 0: print(f"[FAIL] {lid} rc={r.returncode}", file=sys.stderr, flush=True); rc_all = 1; continue
        samples, k = [], 0
        for s in seeds:
            pdir = raw / lid / f"seed_{s}" / "predictions"
            for cif in sorted(pdir.glob(f"{lid}_sample_*.cif"), key=lambda p: int(p.stem.rsplit("_", 1)[1])):
                rank = cif.stem.rsplit("_", 1)[1]; summ = pdir / f"{lid}_summary_confidence_sample_{rank}.json"
                shutil.copy(cif, d / f"sample_{k}.cif")
                samples.append({"sample": k, "seed": s, "native_rank_index": int(rank), "scores": json.loads(summ.read_text()) if summ.exists() else None}); k += 1
        if k != len(seeds) * a.samples_per_seed: print(f"[FAIL] {lid}: {k} samples", file=sys.stderr, flush=True); rc_all = 1; continue
        (d / "manifest.json").write_text(json.dumps({"ligand_id": lid, "smiles": smi, "engine": "mol1", "model": "mol-1-base", "checkpoint_sha256": ck_sha,
            "code_commit": "7480cc41a7c64b5c517709184bdc81c08dbd5fdb", "seeds": seeds, "samples_per_seed": a.samples_per_seed, "n_samples": k,
            "heme_bonded_cys442_sg_fe": not a.no_bond, "msa": str(MSA), "msa_sha256": msa_sha, "steps": a.step, "cycles": a.cycle, "dtype": a.dtype,
            "gpu": os.environ.get("SLURM_JOB_GPUS", "") or os.environ.get("CUDA_VISIBLE_DEVICES", ""), "slurm_job": os.environ.get("SLURM_JOB_ID", ""),
            "wall_seconds_total": round(wall, 1), "samples": samples}, indent=1))
        print(f"[ok] {lid}: {k} samples in {wall:.0f}s", flush=True)
    return rc_all
if __name__ == "__main__": raise SystemExit(main())
