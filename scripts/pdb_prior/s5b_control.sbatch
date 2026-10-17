#!/bin/bash
#SBATCH --job-name=pdbprior_ctl
#SBATCH --partition=short
#SBATCH --cpus-per-task=2
#SBATCH --mem=60G
#SBATCH --time=01:00:00
#SBATCH --output=/scratch/shenoy.am/pdbprior/logs/ctl_%j.log
export TMPDIR=/scratch/shenoy.am/pdbprior/tmp
cd /scratch/shenoy.am/pdbprior
PY=/scratch/shenoy.am/cyp/venv/bin/python
$PY scripts/s5b_control.py /scratch/shenoy.am/pdbprior
$PY scripts/s6_composition.py /scratch/shenoy.am/pdbprior
