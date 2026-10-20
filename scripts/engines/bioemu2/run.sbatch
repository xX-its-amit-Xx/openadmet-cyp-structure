#!/bin/bash
#SBATCH --job-name=be2-run
#SBATCH --partition=gpu
#SBATCH --gres=gpu:a100:1
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=/scratch/shenoy.am/engines/bioemu2/work/%x-%j.log
# Usage: sbatch --export=ALL,LIG=smoke.json,OUT=out_smoke[,TIME] run.sbatch ; public gpu partition, 1 GPU. Resumable (skip-done).
set -eo pipefail
source /scratch/shenoy.am/engines/bioemu2/env.sh
module load python/3.13.5
source $BE/venv/bin/activate
module load cuda/12.8.0 2>/dev/null || true
export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1
nvidia-smi -L || true
python $BE/run_bioemu2.py --ligands $BE/${LIG} --num-samples 10 --out $BE/${OUT} ${EXTRA}
