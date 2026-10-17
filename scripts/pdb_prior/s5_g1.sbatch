#!/bin/bash
#SBATCH --job-name=pdbprior_g1
#SBATCH --partition=short
#SBATCH --cpus-per-task=4
#SBATCH --mem=90G
#SBATCH --time=08:00:00
#SBATCH --output=/scratch/shenoy.am/pdbprior/logs/g1_%j.log
export TMPDIR=/scratch/shenoy.am/pdbprior/tmp
cd /scratch/shenoy.am/pdbprior
/scratch/shenoy.am/cyp/venv/bin/python scripts/s5_g1.py /scratch/shenoy.am/pdbprior
