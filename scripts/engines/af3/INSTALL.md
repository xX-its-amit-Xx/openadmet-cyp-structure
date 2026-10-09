# AF3 on Explorer (repeatable recipe, installed 2026-10-08/09)
Root: /scratch/shenoy.am/engines/af3 (HOME is over quota; env.sh redirects HOME, caches, TMPDIR, CONDA_REGISTER_ENVS=false -- the
last two are REQUIRED: conda's env registration writes to ~/.conda and fails with EDQUOT [Errno 122] otherwise).
1. Source: `git clone --branch v3.0.4 https://github.com/google-deepmind/alphafold3` (commit 85c4d20505fd5cef05eac22b534d4e793971ae69) -> src/alphafold3
2. `sbatch install.sbatch` (partition short, 8 cpu; must be Slurm -- login node SIGKILLs): conda python=3.12.15 only, pip cmake+ninja, system gcc 11.5
   (conda gcc/gxx packages not needed), `pip install .` then `build_data`. Resulting pins: alphafold3 3.0.4, jax/jaxlib 0.10.2,
   jax-cuda12-plugin/pjrt 0.10.2, dm-haiku 0.0.16, tokamax 0.0.12, rdkit 2025.9.4, numpy 2.5.3, nvidia-cudnn-cu12 9.27.0.42.
3. Weights: kaggle model knowledgegraphlover/af3-unzipped/Other/default/1 (private, user's copy of the DeepMind-issued parameters) downloaded via
   a Slurm job (short partition) into weights_dl/af3.bin, 1,146,811,260 bytes, sha256 0df2fb01e7e14ef6cba485bf13251e9ff5fb78531383f560627446b7891a453a.
   Layout matches params.py (`model_dir/*.bin`). Private; non-commercial; no redistribution; outputs not for training.
4. Stage data/: cyp_sequences.fasta, cyp3a4.a3m (sha256 c38c6d52...). Run: `sbatch slurm/af3_run.sbatch lig.json 101 2 out_dir` (H200 used).
GPU nodes have no internet; nothing is fetched at run time.
