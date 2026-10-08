#!/bin/bash
#SBATCH -J cyp3a4dyn-fgstates
#SBATCH -p short
#SBATCH -t 04:00:00
#SBATCH --mem=48G
#SBATCH -c 8
#SBATCH -o /scratch/shenoy.am/cyp3a4_dynamics/logs/fgstates.%j.out
export HOME_CACHE=/scratch/shenoy.am/cyp3a4_dynamics/cache XDG_CACHE_HOME=/scratch/shenoy.am/cyp3a4_dynamics/cache PIP_CACHE_DIR=/scratch/shenoy.am/cyp3a4_dynamics/cache/pip UV_CACHE_DIR=/scratch/shenoy.am/cyp3a4_dynamics/cache/uv CONDA_PKGS_DIRS=/scratch/shenoy.am/cyp3a4_dynamics/cache/conda TMPDIR=/scratch/shenoy.am/cyp3a4_dynamics/tmp
export HOME=/scratch/shenoy.am/cyp3a4_dynamics/home
export PATH=/scratch/shenoy.am/cyp3a4_dynamics/fp/bin:$PATH NPROC=8 OMP_NUM_THREADS=1
module load python/3.13.5
cd /scratch/shenoy.am/cyp3a4_dynamics
SPEC=${SPEC:-rep1=apo_rep1,rep2=apo_rep2,rep3=apo_rep3}
OUTD=${OUTD:-analysis/md_$SLURM_JOB_ID}
./venv/bin/python inputs/fg_states.py runs analysis/stage1 analysis/fg_states $SPEC
