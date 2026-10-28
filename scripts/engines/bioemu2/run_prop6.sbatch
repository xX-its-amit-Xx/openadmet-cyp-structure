#!/bin/bash
#SBATCH --job-name=be2-p6
#SBATCH --partition=gpu
#SBATCH --gres=gpu:v100-sxm2:1
#SBATCH --time=08:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=/scratch/shenoy.am/engines/bioemu2/work/%x-%j.log
# PREREG A6 arm R extension. Usage: sbatch --export=ALL,LIGF=ligs6_A.json run_prop6.sbatch   (lag 1 ns, seeds 1 and 2, resumable per (seed, ligand))
set -eo pipefail
source /scratch/shenoy.am/engines/bioemu2/env.sh
module load python/3.13.5
source $BE/venv/bin/activate
module load cuda/12.8.0 2>/dev/null || true
export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1
python $BE/run_propagate.py --inputs $BE/R6_inputs --ligands $BE/${LIGF} --lag-ns 1.0 --seeds 1 2 --batch-size 4 --out $BE/out_R6_propagate
