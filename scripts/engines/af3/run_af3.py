#!/usr/bin/env python
"""AlphaFold3 co-folding runner for CYP3A4 + HEM(bonded Cys442 SG - Fe) + ligand. Runs ON EXPLORER.

    source /scratch/shenoy.am/engines/af3/env.sh; conda activate $AF3_ROOT/envs/af3
    python run_af3.py --ligands lig.json --seeds 101,102 --samples-per-seed 5

lig.json = {ligand_id: smiles}. Same layout as scripts/engines/opendde/run_opendde.py:
    <out>/<ligand_id>/sample_<k>.cif   k in (seed, native sample) order
    <out>/<ligand_id>/manifest.json    seed, native ranking scores, wall time, weights sha256
    <out>/<ligand_id>/_raw/            untouched AF3 output
Data pipeline is SKIPPED (--run_data_pipeline=false): the staged 6,979-seq MSA goes in as unpairedMsa text,
templates=[]. `--no-bond` is the limitation arm. Weights are private (non-commercial terms); outputs are for
scoring/selection only, never for training.
"""
from __future__ import annotations
import argparse, hashlib, json, os, re, shutil, subprocess, sys, time
from pathlib import Path

AF3 = Path(os.environ.get("AF3_ROOT", "/scratch/shenoy.am/engines/af3"))
SRC = AF3 / "src" / "alphafold3"
MODEL_DIR = AF3 / "weights_dl"
WEIGHTS = MODEL_DIR / "af3.bin"
FASTA = AF3 / "data" / "cyp_sequences.fasta"
MSA = AF3 / "data" / "cyp3a4.a3m"
CYS_POS = 442


def read_cyp3a4(fasta):
    for r in fasta.read_text().split(">")[1:]:
        head, *body = r.splitlines()
        if head.startswith("cyp3a4|"):
            return "".join(body).strip()
    raise SystemExit("cyp3a4 record not found")


def build_job(name, smiles, seq, a3m, seeds, bond=True):
    assert seq[CYS_POS - 1] == "C", "position 442 is not Cys in this construct"
    job = {"name": name, "dialect": "alphafold3", "version": 2, "modelSeeds": seeds,
           "sequences": [
               {"protein": {"id": "A", "sequence": seq, "unpairedMsa": a3m or "", "pairedMsa": "", "templates": []}},
               {"ligand": {"id": "B", "ccdCodes": ["HEM"]}},
               {"ligand": {"id": "C", "smiles": smiles}}]}
    if bond:
        job["bondedAtomPairs"] = [[["A", CYS_POS, "SG"], ["B", 1, "FE"]]]
    return job


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 24), b""):
            h.update(b)
    return h.hexdigest()


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ligands", required=True)
    ap.add_argument("--seeds", default="101")
    ap.add_argument("--samples-per-seed", type=int, default=5)
    ap.add_argument("--out", default=str(AF3 / "out"))
    ap.add_argument("--no-bond", action="store_true")
    ap.add_argument("--no-msa", action="store_true")
    ap.add_argument("--recycles", type=int, default=10)
    ap.add_argument("--flash", default="triton", choices=["triton", "cudnn", "xla"])
    a = ap.parse_args()
    ligs = json.loads(Path(a.ligands).read_text())
    seeds = [int(s) for s in a.seeds.split(",")]
    seq = read_cyp3a4(FASTA)
    a3m = None if a.no_msa else MSA.read_text()
    w_sha = os.environ.get("AF3_WEIGHTS_SHA") or sha256(WEIGHTS)
    out = Path(a.out); rc_all = 0
    for lid, smi in ligs.items():
        d = out / lid
        if (d / "manifest.json").exists():
            print(f"[skip] {lid} done", flush=True); continue
        raw = d / "_raw"
        if raw.exists():
            shutil.rmtree(raw)
        raw.mkdir(parents=True)
        jp = raw / f"{lid}_input.json"
        jp.write_text(json.dumps(build_job(lid, smi, seq, a3m, seeds, not a.no_bond)))
        cmd = [sys.executable, str(SRC / "run_alphafold.py"), f"--json_path={jp}", f"--output_dir={raw}",
               f"--model_dir={MODEL_DIR}", "--run_data_pipeline=false", "--run_inference=true",
               f"--num_diffusion_samples={a.samples_per_seed}", f"--num_recycles={a.recycles}",
               f"--flash_attention_implementation={a.flash}",
               f"--jax_compilation_cache_dir={os.environ.get('JAX_COMPILATION_CACHE_DIR', str(AF3 / 'cache/jax'))}",
               "--force_output_dir=true", "--save_terms_of_use=false"]
        t0 = time.time(); r = subprocess.run(cmd); wall = time.time() - t0
        if r.returncode != 0:
            print(f"[FAIL] {lid} rc={r.returncode}", file=sys.stderr, flush=True); rc_all = 1; continue
        base = next(p for p in raw.iterdir() if p.is_dir())
        samples, k = [], 0
        for s in seeds:
            for sd in sorted(base.glob(f"seed-{s}_sample-*"), key=lambda p: int(p.name.rsplit("-", 1)[1])):
                idx = int(sd.name.rsplit("-", 1)[1])
                cif = next(sd.glob("*_model.cif"))
                shutil.copy(cif, d / f"sample_{k}.cif")
                summ = next(sd.glob("*_summary_confidences.json"))
                samples.append({"sample": k, "seed": s, "native_sample_index": idx,
                                "scores": {kk: vv for kk, vv in json.loads(summ.read_text()).items() if kk != "chain_ids"}})
                k += 1
        rank = {}
        rs = base / "ranking_scores.csv"
        if rs.exists():
            for line in rs.read_text().splitlines()[1:]:
                sd_, sm_, sc_ = line.split(",")
                rank[(int(sd_), int(sm_))] = float(sc_)
        for s_ in samples:
            s_["ranking_score"] = rank.get((s_["seed"], s_["native_sample_index"]), s_["scores"].get("ranking_score"))
        man = {"ligand_id": lid, "smiles": smi, "engine": "alphafold3", "package": "alphafold3 v3.0.4 (85c4d20)",
               "weights": "af3.bin", "weights_sha256": w_sha, "seeds": seeds, "samples_per_seed": a.samples_per_seed,
               "n_samples": k, "heme_bonded_cys442_sg_fe": not a.no_bond,
               "msa": None if a.no_msa else str(MSA), "msa_sha256": None if a.no_msa else sha256(MSA),
               "data_pipeline": False, "recycles": a.recycles, "flash_attention": a.flash,
               "wall_seconds_total_incl_load_compile": round(wall, 1),
               "wall_seconds_per_sample_incl_load_compile": round(wall / max(k, 1), 1), "samples": samples}
        (d / "manifest.json").write_text(json.dumps(man, indent=1))
        print(f"[ok] {lid}: {k} samples in {wall:.0f}s", flush=True)
    return rc_all


if __name__ == "__main__":
    raise SystemExit(main())
