#!/bin/bash
# Login-node install (needs internet). Everything under /scratch/shenoy.am/engines/openbind0.
# Usage: bash install.sh      (run with nohup; log to $OB0/logs/install.log)
set -euo pipefail
source "$(dirname "$0")/env.sh"
cd $OB0
VENV=$OB0/venv
export PATH=$HOME/.local/bin:$PATH
# uv-managed python downloads from github hang on the login node proxy; use the cluster module
source /usr/share/Modules/init/bash
module load python/3.13.5
[ -d $VENV ] || uv venv --python $(which python3) $VENV
source $VENV/bin/activate
# torch first, from the cu126 index (compute nodes have driver >= CUDA 12.8)
uv pip install --no-cache-dir "torch==2.7.1" --index-url https://download.pytorch.org/whl/cu126
# steering-capable source = PR #395 head; v0.5.0 tag kept alongside for the unsteered cross-check
cd $OB0/src
[ -d openfold-3-steer ] || { git clone -q https://github.com/aqlaboratory/openfold-3.git openfold-3-steer; }
(cd openfold-3-steer && git fetch -q origin feature/stereo-steering-framework && git checkout -q fb82034182ca90a75e450f89326d7c36c633f5b5)
# setuptools-scm needs a version when .git is shallow/odd
export SETUPTOOLS_SCM_PRETEND_VERSION=0.5.0.post1
uv pip install --no-cache-dir -e $OB0/src/openfold-3-steer
# scoring / checks
uv pip install --no-cache-dir posebusters gemmi pytest
uv pip freeze > $OB0/logs/pip_freeze.txt
echo INSTALL_DONE
