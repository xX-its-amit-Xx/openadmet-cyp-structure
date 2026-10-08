#!/bin/bash
#SBATCH -J cyp3a4dyn-build
#SBATCH -p short
#SBATCH -t 00:40:00
#SBATCH --mem=8G
#SBATCH -c 2
#SBATCH -o /scratch/shenoy.am/cyp3a4_dynamics/logs/build.%j.out
export HOME_CACHE=/scratch/shenoy.am/cyp3a4_dynamics/cache XDG_CACHE_HOME=/scratch/shenoy.am/cyp3a4_dynamics/cache PIP_CACHE_DIR=/scratch/shenoy.am/cyp3a4_dynamics/cache/pip UV_CACHE_DIR=/scratch/shenoy.am/cyp3a4_dynamics/cache/uv CONDA_PKGS_DIRS=/scratch/shenoy.am/cyp3a4_dynamics/cache/conda TMPDIR=/scratch/shenoy.am/cyp3a4_dynamics/tmp
cd /scratch/shenoy.am/cyp3a4_dynamics
bash inputs/build_amber.sh /scratch/shenoy.am/cyp3a4_dynamics/inputs /scratch/shenoy.am/cyp3a4_dynamics/runs/build
source /shared/EL9/explorer/AMBER/24/amber.sh
python3 inputs/make_restraints.py runs/build
