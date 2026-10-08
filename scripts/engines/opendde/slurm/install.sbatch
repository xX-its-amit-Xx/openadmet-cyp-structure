#!/bin/bash
#SBATCH --job-name=odde-install
#SBATCH --partition=short
#SBATCH --time=02:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --output=/scratch/shenoy.am/engines/opendde/work/install-%j.log
# Route: venv via uv from PyPI (pinned opendde==1.2.0). Needs internet -> runs on a CPU node, not a GPU node.
set -euo pipefail
source /scratch/shenoy.am/engines/opendde/env.sh
cd $ODDE
# github python-build-standalone downloads hang on Explorer, so use the cluster anaconda python (3.12.4)
module load anaconda3/2024.06
[ -d venv ] || uv venv --python /shared/EL9/explorer/anaconda3/2024.06/bin/python venv
source venv/bin/activate
uv pip install --no-cache --torch-backend cu126 'opendde[gpu]==1.2.0' 'posebusters==0.4.4' gemmi
uv pip freeze > $ODDE/work/freeze.txt
opendde --help | head -20 || true
