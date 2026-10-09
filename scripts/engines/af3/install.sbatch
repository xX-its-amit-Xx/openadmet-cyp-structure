#!/bin/bash
#SBATCH -J af3-install
#SBATCH -p short
#SBATCH -t 03:00:00
#SBATCH -c 8 --mem=32G
#SBATCH -o /scratch/shenoy.am/engines/af3/logs/install_%j.out
set -ex
source /scratch/shenoy.am/engines/af3/env.sh
module load miniconda3/25.9.1
conda create -y -p /scratch/shenoy.am/engines/af3/envs/af3 -c conda-forge --override-channels python=3.12
E=/scratch/shenoy.am/engines/af3/envs/af3
export PATH=$E/bin:$PATH
$E/bin/python -V
cd /scratch/shenoy.am/engines/af3/src/alphafold3
$E/bin/python -m pip install --no-cache-dir cmake ninja; export CC=gcc CXX=g++; $E/bin/python -m pip install --no-cache-dir .
$E/bin/build_data
$E/bin/python -m pip list 2>/dev/null | grep -i -E "^(jax|jaxlib|dm-haiku|rdkit|tokamax|alphafold3|numpy|jax-cuda12-plugin|jax-cuda12-pjrt|nvidia-cudnn-cu12) "
df -i /scratch/shenoy.am/engines/af3 | tail -1
