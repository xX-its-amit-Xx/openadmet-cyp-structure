#!/bin/bash
# OpenBind-0 runner. One job at a time (shared 2-job user limit).
#   sbatch --export=ALL,LIGANDS=/path/lig.json,NSAMP=5,SEEDS="42 43",STEER=off,OUTROOT=/scratch/.../out \
#          scripts/engines/openbind0/slurm/run_ob0.sbatch
# Override partition/GPU at submit time, e.g.  sbatch -p gpu-short --gres=gpu:a100:1 ...
#SBATCH --job-name=ob0-run
#SBATCH --partition=gpu-short
#SBATCH --gres=gpu:1
#SBATCH --cpus-per-task=8
#SBATCH --mem=64G
#SBATCH --time=01:30:00
#SBATCH --output=/scratch/shenoy.am/engines/openbind0/logs/%x-%j.out
#SBATCH --error=/scratch/shenoy.am/engines/openbind0/logs/%x-%j.err
set -euo pipefail
OB0=/scratch/shenoy.am/engines/openbind0
source $OB0/scripts/env.sh                      # redirects every cache off $HOME
source /usr/share/Modules/init/bash
module load cuda/12.8.0 python/3.13.5 || true
source $OB0/venv/bin/activate
export OPENFOLD_CACHE=$OB0/cache                 # no ~/.openfold3
export HF_HUB_OFFLINE=1 TRANSFORMERS_OFFLINE=1   # compute nodes have no internet
export http_proxy= https_proxy= HTTP_PROXY= HTTPS_PROXY=
: "${LIGANDS:?set LIGANDS=/path/to/{id:smiles}.json}"
: "${NSAMP:=5}"; : "${SEEDS:=42}"; : "${STEER:=off}"; : "${OUTROOT:=$OB0/out}"
echo "host=$(hostname) job=$SLURM_JOB_ID gpu=$(nvidia-smi --query-gpu=name,memory.total --format=csv,noheader | head -1)"
python -c "import torch,openfold3;print('torch',torch.__version__,'cuda',torch.version.cuda,torch.cuda.is_available())"
python $OB0/scripts/run_ob0.py --ligands "$LIGANDS" --n-samples "$NSAMP" --seeds $SEEDS \
    --steering "$STEER" --out-root "$OUTROOT" ${EXTRA_ARGS:-}
