#!/bin/bash
#SBATCH --job-name=mol1
#SBATCH --partition=gpu
#SBATCH --gres=gpu:a100:1
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=/scratch/shenoy.am/engines/mol1/work/%x-%A_%a.log
# PREREG A8. Env: LIGS (json {id: smiles}) OR array chunk files $M1/data_in/pilot_${SLURM_ARRAY_TASK_ID}.json, OUT (dir), SEEDS (default 101..110).
# Resumable (manifest.json per ligand). Submit pilot as: sbatch --array=1-4%2 (concurrency cap 2 = max 2 GPUs).
# EXTRA = extra `mol pred` args (V100 32GB: "--infer_setting.chunk_size 128 --model.msa_module.msa_chunk_size 512"; memory chunking only, same math).
# GPU type is chosen at submit time (sbatch --gres=gpu:v100-sxm2:1 for the recorded V100 deviation).
set -euo pipefail
source /scratch/shenoy.am/engines/mol1/env.sh
source $M1/venv/bin/activate
module load cuda/12.8.0 gcc 2>/dev/null || module load cuda/12.8.0 || true
export PYTORCH_CUDA_ALLOC_CONF=expandable_segments:True
export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1
nvidia-smi -L || true; python -c "import torch;print(torch.__version__, torch.cuda.get_device_name(0), torch.cuda.get_device_capability(0))"
python $M1/run_mol1.py --ligands "${LIGS:-$M1/data_in/pilot_${SLURM_ARRAY_TASK_ID}.json}" --seeds "${SEEDS:-101,102,103,104,105,106,107,108,109,110}" --samples-per-seed 1 --out "${OUT}" ${EXTRA:+--extra "$EXTRA"}
