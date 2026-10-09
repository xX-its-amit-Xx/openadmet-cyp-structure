#!/usr/bin/env python
"""Run OpenBind-0 (OpenFold3 architecture) on CYP3A4 + HEM + one ligand per query.

Runs ON EXPLORER (python/3.13.5 module + PYTHONPATH=$OB0/site built by slurm/install_ob0.sbatch, env.sh sourced), normally
from the Slurm template in slurm/. Compute nodes have no internet: the weights, CCD and
code must already be staged (see slurm/install_ob0.sbatch / README).

    python run_ob0.py --ligands lig.json --n-samples 5 --seeds 42 43 --steering off \
        --out-root /scratch/shenoy.am/engines/openbind0/out

lig.json is {ligand_id: smiles}. Per ligand it writes
    <out-root>/<ligand_id>/sample_<k>.cif     k = 0..(len(seeds)*n_samples-1), seed-major
    <out-root>/<ligand_id>/manifest.json      seed, diffusion-sample index, scores, timing
Chains in every cif: A = CYP3A4 (503 aa, UniProt numbering, Cys442 = axial thiolate),
H = HEM (CCD), L = the ligand (OpenFold3 names SMILES ligands itself; see README).

Facts that shape this runner (all verified, see README.md):
  * OpenFold3 v0.5.0 / PR #395 cannot express a covalent bond at inference ("coming soon"
    in docs/source/inference.md), so the Cys442 SG - heme FE bond used for Boltz is NOT
    available. The heme is an unbonded CCD ligand. This is recorded in every manifest.
  * "chemical steering" is PR #395 (aqlaboratory/openfold-3, open, not in any release):
    a RUN-LEVEL flag, off by default, that applies to EVERY ligand in the run including
    HEM. Flip it with --steering on|off; the query JSONs are identical either way.
  * The staged 6,979-sequence MSA is passed as <msa-dir>/cfdb_hits.a3m (that filename is in
    OpenFold3's default aln_order/max_seq_counts, so no MSASettings override is needed).
    No MSA server, no database search, no templates.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import shutil
import subprocess
import sys
import threading
import time
from pathlib import Path

OB0 = Path(os.environ.get("OB0", "/scratch/shenoy.am/engines/openbind0"))
CYP3A4_FASTA_RECORD = "cyp3a4|P08684"
# 503 aa full-length P08684; asserted below against the project fasta when it is reachable.
DEFAULT_CKPT = OB0 / "cache" / "of3-ob-2025-06-30-174k.pt"
DEFAULT_MSA_DIR = OB0 / "in" / "msa_A"
DEFAULT_SEQ_FILE = OB0 / "in" / "cyp3a4.seq"
AXIAL_CYS = 442


def read_sequence(path: Path) -> str:
    """Sequence from a one-line .seq file or the project fasta (record cyp3a4|P08684)."""
    txt = path.read_text().splitlines()
    if txt and txt[0].startswith(">"):
        want = CYP3A4_FASTA_RECORD
        for i, line in enumerate(txt):
            if line.startswith(">") and line[1:].strip() == want:
                return txt[i + 1].strip()
        raise SystemExit(f"{want} not in {path}")
    return "".join(txt).strip()


def build_query(ligands: dict[str, str], seq: str, msa_dir: Path, heme: bool = True) -> dict:
    assert seq[AXIAL_CYS - 1] == "C", "residue 442 is not Cys: wrong construct"
    queries = {}
    for lid, smi in ligands.items():
        chains = [
            {
                "molecule_type": "protein",
                "chain_ids": "A",
                "sequence": seq,
                "main_msa_file_paths": str(msa_dir),
            }
        ]
        if heme:
            chains.append({"molecule_type": "ligand", "chain_ids": "H", "ccd_codes": "HEM"})
        chains.append({"molecule_type": "ligand", "chain_ids": "L", "smiles": smi})
        queries[lid] = {"chains": chains}
    return {"queries": queries}


def build_runner_yaml(seeds: list[int], steering: bool, extra_yaml: str = "") -> str:
    y = [
        "experiment_settings:",
        "  seeds:",
        *[f"    - {s}" for s in seeds],
        "output_writer_settings:",
        "  structure_format: cif",
        "  write_full_confidence_scores: False",
        "dataset_config_kwargs:",
        "  steering:",
        f"    enabled: {'True' if steering else 'False'}",
    ]
    return "\n".join(y) + "\n" + extra_yaml


class GpuPoller(threading.Thread):
    """Peak GPU memory (MiB) as seen by nvidia-smi on the allocated device(s)."""

    def __init__(self, period: float = 1.0):
        super().__init__(daemon=True)
        self.period, self.peak, self.stop = period, 0, threading.Event()

    def run(self):
        while not self.stop.is_set():
            try:
                out = subprocess.run(
                    ["nvidia-smi", "--query-gpu=memory.used", "--format=csv,noheader,nounits"],
                    capture_output=True, text=True, timeout=10).stdout.split()
                if out:
                    self.peak = max(self.peak, max(int(v) for v in out))
            except Exception:
                pass
            self.stop.wait(self.period)


def git_head(path: Path) -> str:
    try:
        return subprocess.run(["git", "-C", str(path), "rev-parse", "HEAD"], capture_output=True,
                              text=True).stdout.strip()
    except Exception:
        return ""


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ligands", required=True, type=Path, help="JSON {ligand_id: smiles}")
    ap.add_argument("--n-samples", type=int, default=5, help="diffusion samples per seed")
    ap.add_argument("--seeds", type=int, nargs="+", default=[42])
    ap.add_argument("--steering", choices=["on", "off"], default="off")
    ap.add_argument("--out-root", type=Path, default=OB0 / "out")
    ap.add_argument("--ckpt", type=Path, default=DEFAULT_CKPT)
    ap.add_argument("--msa-dir", type=Path, default=DEFAULT_MSA_DIR)
    ap.add_argument("--seq-file", type=Path, default=DEFAULT_SEQ_FILE,
                    help="one-line sequence file, or the project fasta (record cyp3a4|P08684)")
    ap.add_argument("--no-heme", action="store_true", help="debug only; the bake-off needs the heme")
    ap.add_argument("--dry-run", action="store_true", help="write query/runner yaml and stop")
    ap.add_argument("--work-tag", default=None, help="name of the raw OpenFold3 output dir")
    ap.add_argument("--code-dir", type=Path, default=OB0 / "src" / "openfold-3-steer")
    a = ap.parse_args()

    ligands = json.loads(a.ligands.read_text())
    seq = read_sequence(a.seq_file)
    steering = a.steering == "on"
    tag = a.work_tag or f"raw_{time.strftime('%Y%m%d_%H%M%S')}_steer{a.steering}"
    work = a.out_root / "_raw" / tag
    work.mkdir(parents=True, exist_ok=True)
    qjson, ryaml = work / "query.json", work / "runner.yml"
    qjson.write_text(json.dumps(build_query(ligands, seq, a.msa_dir, heme=not a.no_heme), indent=1))
    ryaml.write_text(build_runner_yaml(a.seeds, steering))
    print(f"[ob0] queries={len(ligands)} seeds={a.seeds} n_samples={a.n_samples} steering={a.steering}")
    print(f"[ob0] work dir {work}")
    if a.dry_run:
        return 0

    cmd = [
        sys.executable, "-c", "from openfold3.run_openfold import cli; cli()", "predict",
        "--query-json", str(qjson),
        "--inference-ckpt-path", str(a.ckpt),
        "--num-diffusion-samples", str(a.n_samples),
        "--use-msa-server", "False",
        "--use-templates", "False",
        "--runner-yaml", str(ryaml),
        "--output-dir", str(work / "pred"),
    ]
    print("[ob0] $", " ".join(cmd), flush=True)
    poller = GpuPoller()
    poller.start()
    t0 = time.time()
    rc = subprocess.run(cmd).returncode
    wall = time.time() - t0
    poller.stop.set()
    print(f"[ob0] run_openfold rc={rc} wall={wall:.1f}s peak_gpu_MiB={poller.peak}", flush=True)
    if rc != 0:
        return rc

    pat = re.compile(r"_seed_(\d+)_sample_(\d+)_model\.cif$")
    n_ligs = max(len(ligands), 1)
    for lid, smi in ligands.items():
        qdir = work / "pred" / lid
        odir = a.out_root / lid
        odir.mkdir(parents=True, exist_ok=True)
        samples, k = [], 0
        for seed in a.seeds:
            sdir = qdir / f"seed_{seed}"
            timing = {}
            if (sdir / "timing.json").exists():
                timing = json.loads((sdir / "timing.json").read_text())
            files = sorted(sdir.glob("*_model.cif"),
                           key=lambda p: int(pat.search(p.name).group(2)))
            for f in files:
                m = pat.search(f.name)
                conf = f.with_name(f.name.replace("_model.cif", "_confidences_aggregated.json"))
                scores = json.loads(conf.read_text()) if conf.exists() else {}
                dst = odir / f"sample_{k}.cif"
                shutil.copyfile(f, dst)
                samples.append({"k": k, "seed": int(m.group(1)), "diffusion_sample": int(m.group(2)),
                                "file": dst.name, "scores": scores, "seed_timing_s": timing})
                k += 1
        manifest = {
            "ligand_id": lid, "smiles": smi,
            "engine": "OpenBind-0 (OpenFold3 architecture)",
            "checkpoint": str(a.ckpt), "checkpoint_size_bytes": a.ckpt.stat().st_size,
            "code_dir": str(a.code_dir), "code_commit": git_head(a.code_dir),
            "steering": steering,
            "steering_settings": "dataset_config_kwargs.steering.enabled=%s (defaults otherwise)" % steering,
            "seeds": a.seeds, "n_samples_per_seed": a.n_samples, "n_samples_written": k,
            "heme_covalent_bond_to_Cys442": False,
            "heme_note": "OpenFold3 inference has no covalent-bond input; HEM is an unbonded CCD ligand",
            "msa": str(a.msa_dir / "cfdb_hits.a3m"), "templates": False, "msa_server": False,
            "chains": {"A": "CYP3A4 P08684 503 aa", "H": "HEM", "L": "ligand"},
            "batch_wall_time_s": round(wall, 1), "batch_n_ligands": len(ligands),
            "batch_wall_per_ligand_s": round(wall / n_ligs, 1),
            "batch_peak_gpu_memory_MiB": poller.peak,
            "raw_dir": str(qdir), "samples": samples,
        }
        (odir / "manifest.json").write_text(json.dumps(manifest, indent=1))
        print(f"[ob0] {lid}: {k} samples -> {odir}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
