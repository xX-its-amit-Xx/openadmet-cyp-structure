#!/bin/bash
# Build the OB0 python environment inside a CPU Slurm job.
# Why a job + node-local build: login-node pip/uv installs get SIGKILLed or hang, and pip
# installing ~7 GB of torch/CUDA wheels directly onto the NFS /scratch ran at ~50 MB/min.
# So: pip install --target onto node-local /tmp (fast), then ONE streaming tar copy to /scratch.
# Result: $OB0/site (add to PYTHONPATH); no venv needed. Uses the cluster python/3.13.5 module.
#SBATCH --job-name=ob0-install
#SBATCH --partition=short
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/shenoy.am/engines/openbind0/logs/%x-%j.out
#SBATCH --error=/scratch/shenoy.am/engines/openbind0/logs/%x-%j.err
set -euo pipefail
OB0=/scratch/shenoy.am/engines/openbind0
source $OB0/scripts/env.sh
source /usr/share/Modules/init/bash
module load python/3.13.5
export http_proxy=${http_proxy:-http://10.99.0.130:3128} https_proxy=${https_proxy:-http://10.99.0.130:3128}
export PIP_NO_CACHE_DIR=1 PYTHONDONTWRITEBYTECODE=1
echo "host=$(hostname) proxy=$https_proxy"
L=/tmp/ob0build.$SLURM_JOB_ID; mkdir -p $L; export TMPDIR=$L
python3 -m venv $L/venv; source $L/venv/bin/activate
pip install -q -U pip setuptools wheel "setuptools-scm>=8"
SRC=$OB0/src/openfold-3-steer
if [ ! -d $SRC ]; then git clone -q https://github.com/aqlaboratory/openfold-3.git $SRC; fi
(cd $SRC && git fetch -q origin feature/stereo-steering-framework && git checkout -q fb82034182ca90a75e450f89326d7c36c633f5b5 && git log -1 --format=%H)
export SETUPTOOLS_SCM_PRETEND_VERSION=0.5.0.post1
IDX="--find-links $OB0/wheelhouse --extra-index-url https://download.pytorch.org/whl/cu126"
pip install $IDX "torch==2.7.1" 
pip install $IDX $SRC posebusters gemmi pytest requests     # non-editable: package copied into site-packages
pip freeze > $OB0/logs/pip_freeze.txt
SP=$(python -c "import sysconfig;print(sysconfig.get_paths()['purelib'])")
du -sh $SP
rm -rf $OB0/site.new; mkdir -p $OB0/site.new
tar -C $SP -cf - . | tar -C $OB0/site.new -xf -
mv -T $OB0/site.new $OB0/site 2>/dev/null || { rm -rf $OB0/site; mv $OB0/site.new $OB0/site; }
mkdir -p $OB0/bin; cp $L/venv/bin/{run_openfold,setup_openfold} $OB0/bin/ 2>/dev/null || true
PYTHONPATH=$OB0/site python -c "import torch,openfold3;print('torch',torch.__version__,torch.version.cuda);print(openfold3.__file__)"
rm -rf $L
echo INSTALL_DONE
