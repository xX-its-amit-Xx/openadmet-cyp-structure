#!/bin/bash
#SBATCH --job-name=pdbprior_s2
#SBATCH --partition=short
#SBATCH --cpus-per-task=1
#SBATCH --mem=12G
#SBATCH --time=06:00:00
#SBATCH --array=0-79%15
#SBATCH --output=/scratch/shenoy.am/pdbprior/logs/s2_%a.log
export TMPDIR=/scratch/shenoy.am/pdbprior/tmp
cd /scratch/shenoy.am/pdbprior
/scratch/shenoy.am/cyp/venv/bin/python scripts/s2_extract.py /scratch/shenoy.am/pdbprior $SLURM_ARRAY_TASK_ID 80
