#!/bin/bash
#SBATCH --job-name=odde-smoke
#SBATCH --partition=gpu-short
#SBATCH --gres=gpu:a100:1   # V100-32GB OOMs (job 10928986, fp32 forced, torch kernels); use A100-80G/H200
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=/scratch/shenoy.am/engines/opendde/work/smoke-%j.log
# Template for any run: set LIGANDS (json {id: smiles}), SEEDS, SPS (samples per seed), OUT.
set -euo pipefail
source /scratch/shenoy.am/engines/opendde/env.sh
source $ODDE/venv/bin/activate
module load cuda/12.8.0 2>/dev/null || true
export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1
LIGANDS=${LIGANDS:-$ODDE/data/smoke_ligands.json}
SEEDS=${SEEDS:-101,102}
SPS=${SPS:-1}
OUT=${OUT:-$ODDE/out}
nvidia-smi --query-gpu=name,memory.total --format=csv
( while true; do nvidia-smi --query-gpu=timestamp,memory.used,utilization.gpu --format=csv,noheader >> $ODDE/work/gpumem-$SLURM_JOB_ID.csv; sleep 5; done ) &
MON=$!
python /scratch/shenoy.am/engines/opendde/run_opendde.py --ligands $LIGANDS --seeds $SEEDS --samples-per-seed $SPS --out $OUT
kill $MON || true
sort -t, -k2 -n $ODDE/work/gpumem-$SLURM_JOB_ID.csv | tail -1
