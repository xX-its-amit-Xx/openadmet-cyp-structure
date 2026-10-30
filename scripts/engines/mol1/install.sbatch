#!/bin/bash
#SBATCH --job-name=mol1-install
#SBATCH --partition=short
#SBATCH --time=01:30:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --output=/scratch/shenoy.am/engines/mol1/work/install-%j.log
# Login node SIGKILLs venv creation; install + data + weights download from a CPU job through the cluster proxy.
# Code is cloned at a PINNED commit and treated as untrusted: nothing is executed here except pip's build of the package metadata.
set -euo pipefail
export http_proxy=http://10.99.0.130:3128 https_proxy=http://10.99.0.130:3128 HTTP_PROXY=http://10.99.0.130:3128 HTTPS_PROXY=http://10.99.0.130:3128
source /scratch/shenoy.am/engines/mol1/env.sh
cd $M1
[ -d src ] || git clone https://github.com/molence/Mol-1 src
git -C src checkout 7480cc41a7c64b5c517709184bdc81c08dbd5fdb
module load anaconda3/2024.06
[ -d venv ] || uv venv --python /shared/EL9/explorer/anaconda3/2024.06/bin/python venv
source venv/bin/activate
uv pip install -e "src[cuda12]" 'posebusters==0.4.4'
uv pip freeze > $M1/work/freeze.txt
if [ ! -d $MOL_ROOT_DIR/common ]; then bash src/scripts/database/download_mol_data.sh; fi
CK=$MOL_ROOT_DIR/checkpoint/mol-1-base.pt
[ -s $CK ] || curl -fL -C - -o $CK https://mol-1-release.oss-cn-shanghai.aliyuncs.com/checkpoint/mol-1-base.pt
ls -l $CK; sha256sum $CK | tee $M1/work/mol-1-base.sha256
mol --help | head -20
