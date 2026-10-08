#!/bin/bash
#SBATCH -J cyp3a4dyn-mkenv2
#SBATCH -p short
#SBATCH -t 01:30:00
#SBATCH --mem=16G
#SBATCH -c 2
#SBATCH -o /scratch/shenoy.am/cyp3a4_dynamics/logs/mkenv2.%j.out
export HOME_CACHE=/scratch/shenoy.am/cyp3a4_dynamics/cache XDG_CACHE_HOME=/scratch/shenoy.am/cyp3a4_dynamics/cache PIP_CACHE_DIR=/scratch/shenoy.am/cyp3a4_dynamics/cache/pip UV_CACHE_DIR=/scratch/shenoy.am/cyp3a4_dynamics/cache/uv CONDA_PKGS_DIRS=/scratch/shenoy.am/cyp3a4_dynamics/cache/conda TMPDIR=/scratch/shenoy.am/cyp3a4_dynamics/tmp
# redirect HOME too so conda/pip never write to the real (over-quota) home
export HOME=/scratch/shenoy.am/cyp3a4_dynamics/home
set -x
cd /scratch/shenoy.am/cyp3a4_dynamics
module load python/3.13.5
python3 -m venv venv
./venv/bin/pip install --no-cache-dir -q numpy scipy pandas gemmi mdtraj MDAnalysis prody matplotlib biopython
./venv/bin/python -c "import numpy,scipy,pandas,gemmi,mdtraj,MDAnalysis,prody,matplotlib;print(\"venv imports ok\")"
module load miniconda3/25.9.1
conda create -y -p /scratch/shenoy.am/cyp3a4_dynamics/fp -c conda-forge --override-channels fpocket
ls fp/bin | grep pocket
df -h /scratch/shenoy.am | tail -1
