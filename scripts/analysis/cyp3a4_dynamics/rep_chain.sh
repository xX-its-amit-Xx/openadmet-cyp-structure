#!/bin/bash
#SBATCH -p sharing
#SBATCH --gres=gpu:1
#SBATCH -t 01:00:00
#SBATCH -c 2
#SBATCH --mem=16G
# Self-resubmitting 1-hour GPU job (the 'sharing' partition caps jobs at 1 h).  Needs --export=ALL,REP=<n>,TARGET=<ns>.
# Every job runs the resumable run_rep.sh, which only starts a 5-ns segment if >= ~12 min remain, then resubmits itself
# unless the replica is finished or pmemd failed.
S=/scratch/shenoy.am/cyp3a4_dynamics
export HOME_CACHE=$S/cache XDG_CACHE_HOME=$S/cache PIP_CACHE_DIR=$S/cache/pip UV_CACHE_DIR=$S/cache/uv CONDA_PKGS_DIRS=$S/cache/conda TMPDIR=$S/tmp
export HOME=$S/home
mkdir -p $S/runs/apo_rep$REP; echo "$(date +%T) job $SLURM_JOB_ID on $(hostname): $(nvidia-smi -L | head -1)" >> $S/runs/apo_rep$REP/jobs.log
END_BY=$(( $(date +%s) + 44*60 ))
bash $S/inputs/run_rep.sh $S/runs/build $S/runs/apo_rep$REP $((REP*7+11)) $TARGET $END_BY
rc=$?
echo "$(date +%T) job $SLURM_JOB_ID rc=$rc" >> $S/runs/apo_rep$REP/jobs.log
F=$S/runs/apo_rep$REP/fails
if [ $rc -eq 0 ]; then rm -f $F; else echo x >> $F; fi
NF=$( [ -f $F ] && wc -l < $F || echo 0 )
# resubmit unless the replica finished; a failed segment (e.g. a transient GPU fault) is retried, but give up after 3 consecutive failures
if [ ! -f $S/runs/apo_rep$REP/finished ] && [ $NF -lt 3 ]; then
  sbatch -J cyp3a4dyn-apo-rep$REP --gres=${GRES:-gpu:a100:1} -o $S/logs/rep$REP.%j.out --export=ALL,REP=$REP,TARGET=$TARGET,GRES=${GRES:-gpu:a100:1} $S/inputs/rep_chain.sh
fi
