#!/bin/bash
#SBATCH --job-name=odde-pilot
#SBATCH --partition=gpu
#SBATCH --gres=gpu:a100:1
#SBATCH --time=06:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=/scratch/shenoy.am/engines/opendde/work/pilot-%x-%j.log
# PREREG_engine_bakeoff.md pilot: 10 samples per ligand (seeds 101..110, 1 sample each).
# Usage: sbatch --export=ALL,CHUNKS="2 3 4" pilot.sbatch . The per-user submit limit allows ONE job at a time and a running job counts against it,
# so in-job self-resubmission fails; run all remaining chunks inside one long job instead. Resumable: run_opendde.py skips finished samples.
set -euo pipefail
source /scratch/shenoy.am/engines/opendde/env.sh
source $ODDE/venv/bin/activate
module load cuda/12.8.0 2>/dev/null || true
export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1
for CHUNK in ${CHUNKS:-1 2 3 4}; do
  python $ODDE/run_opendde.py --ligands $ODDE/data/pilot_${CHUNK}.json --seeds 101,102,103,104,105,106,107,108,109,110 --samples-per-seed 1 --out $ODDE/out_pilot
done
