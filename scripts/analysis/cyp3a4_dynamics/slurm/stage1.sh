#!/bin/bash
#SBATCH -J cyp3a4dyn-stage1
#SBATCH -p short
#SBATCH -t 04:00:00
#SBATCH --mem=24G
#SBATCH -c 8
#SBATCH -o /scratch/shenoy.am/cyp3a4_dynamics/logs/stage1.%j.out
export HOME_CACHE=/scratch/shenoy.am/cyp3a4_dynamics/cache XDG_CACHE_HOME=/scratch/shenoy.am/cyp3a4_dynamics/cache PIP_CACHE_DIR=/scratch/shenoy.am/cyp3a4_dynamics/cache/pip UV_CACHE_DIR=/scratch/shenoy.am/cyp3a4_dynamics/cache/uv CONDA_PKGS_DIRS=/scratch/shenoy.am/cyp3a4_dynamics/cache/conda TMPDIR=/scratch/shenoy.am/cyp3a4_dynamics/tmp
export HOME=/scratch/shenoy.am/cyp3a4_dynamics/home
export PATH=/scratch/shenoy.am/cyp3a4_dynamics/fp/bin:$PATH
module load python/3.13.5
cd /scratch/shenoy.am/cyp3a4_dynamics
fpocket -h 2>&1 | head -2
./venv/bin/python inputs/stage1_ensemble.py inputs/rcsb122 /scratch/shenoy.am/cyp3a4_dynamics/inputs/ligand_observations.csv inputs/apo_entry_classification.json analysis/stage1
