#!/bin/bash
#SBATCH --job-name=odde-pilot
#SBATCH --partition=gpu-short
#SBATCH --gres=gpu:a100:1
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --output=/scratch/shenoy.am/engines/opendde/work/pilot-%x-%j.log
# PREREG_engine_bakeoff.md pilot: 10 samples per ligand (seeds 101..110, 1 sample each). Usage: sbatch --export=ALL,CHUNK=1 pilot.sbatch
set -euo pipefail
source /scratch/shenoy.am/engines/opendde/env.sh
source $ODDE/venv/bin/activate
module load cuda/12.8.0 2>/dev/null || true
export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1
python $ODDE/run_opendde.py --ligands $ODDE/data/pilot_${CHUNK}.json --seeds 101,102,103,104,105,106,107,108,109,110 --samples-per-seed 1 --out $ODDE/out_pilot
# chain: the per-user submit limit allows one job at a time, so each chunk submits the next when it finishes
if [ "${CHUNK}" -lt 4 ]; then
  cd /scratch/shenoy.am/engines/opendde && for try in 1 2 3 4 5 6; do
    sbatch --parsable --job-name=odde-pilot$((CHUNK+1)) --export=ALL,CHUNK=$((CHUNK+1)) pilot.sbatch && break || sleep 30
  done
fi
