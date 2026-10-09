#!/bin/bash
# CPU job: run smoke_check.py (PoseBusters + geometry + LDDT-PLI vs crystal) on the smoke ligand's outputs.
#SBATCH --job-name=ob0-check
#SBATCH --partition=short
#SBATCH --cpus-per-task=2
#SBATCH --mem=16G
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/shenoy.am/engines/openbind0/logs/%x-%j.out
#SBATCH --error=/scratch/shenoy.am/engines/openbind0/logs/%x-%j.err
set -uo pipefail
OB0=/scratch/shenoy.am/engines/openbind0
source $OB0/scripts/env.sh
source /usr/share/Modules/init/bash; module load python/3.13.5
export PYTHONPATH=$OB0/site:$OB0/pycode TMPDIR=/tmp/ob0chk.$SLURM_JOB_ID; mkdir -p $TMPDIR
SM=$(python -c "import json;print(json.load(open('$OB0/in/smoke_ligands.json'))['G0J'])")
for d in out out_steer; do
  python $OB0/scripts/smoke_check.py --out-dir $OB0/$d/G0J --smiles "$SM" \
     --crystal $OB0/in/ref/6DA8.cif --crystal-ligand G0J --tag $d || echo "check failed for $d"
done
rm -rf $TMPDIR
