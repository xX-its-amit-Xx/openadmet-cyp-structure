#!/bin/bash
#SBATCH -J cyp3a4dyn-hmr
#SBATCH -p short
#SBATCH -t 00:20:00
#SBATCH --mem=4G
#SBATCH -o /scratch/shenoy.am/cyp3a4_dynamics/logs/hmr.%j.out
cd /scratch/shenoy.am/cyp3a4_dynamics/runs/build
python3 ../../inputs/hmr.py system.prmtop system_hmr.prmtop
module load AMBER/24; source /shared/EL9/explorer/AMBER/24/amber.sh
ambpdb -p system_hmr.prmtop -c system.inpcrd > /dev/null && echo prmtop-readable-by-ambpdb
python3 - <<P
import re
t=open("system_hmr.prmtop").read(); print("flags", len(re.findall("%FLAG",t)))
P
