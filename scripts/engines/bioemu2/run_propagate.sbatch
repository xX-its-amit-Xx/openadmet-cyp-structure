#!/bin/bash
#SBATCH --job-name=be2-prop
#SBATCH --partition=gpu
#SBATCH --gres=gpu:a100:1
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=/scratch/shenoy.am/engines/bioemu2/work/%x-%j.log
# PREREG A5 arm R. Public gpu partition, 1 GPU, resumable. Usage: sbatch run_propagate.sbatch   (lag 1 ns, seeds 1 and 2)
set -eo pipefail
source /scratch/shenoy.am/engines/bioemu2/env.sh
module load python/3.13.5
source $BE/venv/bin/activate
module load cuda/12.8.0 2>/dev/null || true
export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1
nvidia-smi -L || true
python $BE/run_propagate.py --inputs $BE/R_inputs --ligands $BE/pilot.json --lag-ns 1.0 --seeds 1 2 --out $BE/out_R_propagate
