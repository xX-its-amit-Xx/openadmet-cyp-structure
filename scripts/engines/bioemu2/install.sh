#!/bin/bash
# Run on the Explorer LOGIN node (internet). Creates venv + installs wheel with cuda12 extra + downloads checkpoint.
set -eo pipefail
source /scratch/shenoy.am/engines/bioemu2/env.sh
module load python/3.13.5
cd $BE
[ -d venv ] || python3 -m venv venv
source venv/bin/activate
pip install --upgrade pip
pip install "$BE/pkg/bioemu2-0.1.0rc0-py3-none-any.whl[cuda12]" --extra-index-url https://download.pytorch.org/whl/cu126
python - <<'PY'
from bioemu2.checkpoints import get_checkpoint_files
print(get_checkpoint_files("bioemu2-preview"))
PY
echo INSTALL_DONE
