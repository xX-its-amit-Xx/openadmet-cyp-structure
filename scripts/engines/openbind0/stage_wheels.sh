#!/bin/bash
# LOGIN NODE (internet). Download every wheel/sdist into a local wheelhouse; no installing here
# (installing ~5 GB of torch/CUDA wheels on the login node got the process SIGKILLed).
set -uo pipefail
source "$(dirname "$0")/env.sh"
source /usr/share/Modules/init/bash; module load python/3.13.5
cd $OB0; mkdir -p wheelhouse
# `python -m venv` (ensurepip) is SIGKILLed on the login node and `uv pip` hangs here; bootstrap pip from its wheel
mkdir -p $OB0/boot_whl
[ -f $OB0/boot_whl/pip.whl ] || curl -sSfL -o $OB0/boot_whl/pip.whl "$(curl -sSf https://pypi.org/pypi/pip/json | python3 -c 'import json,sys;d=json.load(sys.stdin);print([u["url"] for u in d["urls"] if u["filename"].endswith(".whl")][0])')"
[ -d bootstrap ] || python3 -m venv --without-pip bootstrap
bootstrap/bin/python $OB0/boot_whl/pip.whl/pip install --no-cache-dir -q pip setuptools wheel setuptools-scm
source bootstrap/bin/activate
cd $OB0/src
[ -d openfold-3-steer ] || git clone -q https://github.com/aqlaboratory/openfold-3.git openfold-3-steer
(cd openfold-3-steer && git fetch -q origin feature/stereo-steering-framework && git checkout -q fb82034182ca90a75e450f89326d7c36c633f5b5)
export SETUPTOOLS_SCM_PRETEND_VERSION=0.5.0.post1
cd $OB0
until pip download --no-cache-dir -d wheelhouse "torch==2.7.1" --index-url https://download.pytorch.org/whl/cu126 --extra-index-url https://pypi.org/simple; do echo retry torch; sleep 10; done
until pip download --no-cache-dir -d wheelhouse $OB0/src/openfold-3-steer posebusters gemmi pytest requests \
      --extra-index-url https://download.pytorch.org/whl/cu126; do echo retry rest; sleep 10; done
ls wheelhouse | wc -l; du -sh wheelhouse
echo STAGE_DONE
