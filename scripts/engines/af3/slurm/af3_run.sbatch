#!/bin/bash
# Usage: sbatch af3_run.sbatch <ligands.json> <seeds> <samples_per_seed> [out_dir]
# GPU nodes have NO internet: everything (src, env, weights, MSA) must already be under /scratch/shenoy.am/engines/af3.
# A100-80G or H200 required (smoke test used H200) (JAX AF3 on 503+HEM+ligand tokens). Partition/gres below: edit as available.
#SBATCH -J af3-run
#SBATCH -p gpu
#SBATCH --gres=gpu:h200:1
#SBATCH -c 8
#SBATCH --mem=64G
#SBATCH -t 04:00:00
#SBATCH -o /scratch/shenoy.am/engines/af3/logs/run_%j.out
set -eo pipefail
source /scratch/shenoy.am/engines/af3/env.sh
export PATH=$AF3_ROOT/envs/af3/bin:$PATH
export XLA_FLAGS="--xla_gpu_enable_triton_gemm=false"
export XLA_PYTHON_CLIENT_PREALLOCATE=true XLA_CLIENT_MEM_FRACTION=0.95
nvidia-smi --query-gpu=name,memory.total --format=csv
( while true; do nvidia-smi --query-gpu=timestamp,memory.used --format=csv,noheader >> $AF3_ROOT/logs/gpumem_$SLURM_JOB_ID.csv; sleep 5; done ) &
$AF3_ROOT/envs/af3/bin/python ${AF3_RUNNER:-$AF3_ROOT/run_af3.py} --ligands "$1" --seeds "$2" --samples-per-seed "$3" --out "${4:-$AF3_ROOT/out}"
