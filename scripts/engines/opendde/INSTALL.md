# OpenDDE on Explorer: install and run recipe (verified 2026-10-08)

Route: venv (not apptainer). Everything under /scratch/shenoy.am/engines/opendde (HOME is over quota).

Pins
- PyPI `opendde==1.2.0` (extra `[gpu]`), torch 2.7.1+cu126, cuequivariance 0.10.0, numpy 2.4.1, rdkit 2025.9.3; full list in data/processed/engines/opendde/pip_freeze.txt
- Python 3.12.4 (cluster `anaconda3/2024.06`; uv's own python download hangs on Explorer)
- Checkpoint `opendde.pt` from HF aurekaresearch/OpenDDE (repo sha 02c183584847af2a8c7e39ff591f95f47126b1f7), sha256 7b826620390afad877ee2babc6a4d0df81b94d3a0be030959853d6a7da0807cc (matches the repo's config.json), 2,625,249,069 bytes
- Runtime data (login node, curl): HF common/{components.cif, components.cif.rdkit_mol.pkl, obsolete_to_successor.json, release_date_cache.json} -> $ODDE/data/common ; checkpoint -> $ODDE/data/checkpoint/opendde.pt ; OPENDDE_ROOT_DIR=$ODDE/data
- Not used: docker image aurekaresearch/opendde:v1 (not pulled)

Steps
1. mkdir -p /scratch/shenoy.am/engines/opendde; copy env.sh there (source it everywhere; it also redirects TRITON_CACHE_DIR etc.)
2. Download checkpoint + common files (login node) as above.
3. `sbatch slurm/install.sbatch` (partition short; CPU nodes DO have PyPI access; job 10928926 took 3 min 16 s).
4. Copy data/external/cyp_sequences.fasta, data/reference/cyp3a4.a3m, run_opendde.py to $ODDE/ (data/ for the first two).
5. `LIGANDS=... SEEDS=101,102,... SPS=1 sbatch slurm/smoke.sbatch` (A100 80G or H200; V100-32G OOMs).
