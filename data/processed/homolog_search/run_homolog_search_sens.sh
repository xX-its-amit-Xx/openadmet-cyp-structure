#!/bin/bash
#SBATCH --job-name=cyp-homolog-sens
#SBATCH --partition=short
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=12:00:00
#SBATCH --output=/scratch/shenoy.am/homolog_search/out_sens/slurm_sens_%j.log
# Structure-only homolog search of CYP3A4 (1TQN) fragments against PDB and AlphaFold/Swiss-Prot.
# No result cap (the web server stops at ~1000 hits, which are all P450s). Filtering out P450s happens afterwards.
set -u
D=/scratch/shenoy.am/homolog_search; FS=$D/foldseek/bin/foldseek; cd $D
export http_proxy=http://10.99.0.130:3128 https_proxy=http://10.99.0.130:3128
for DB in PDB Alphafold/Swiss-Prot; do
  N=$(echo $DB | tr '/' '_')
  if [ ! -f db/$N.dbtype ]; then echo "[$(date +%T)] downloading $DB"; $FS databases $DB db/$N tmp --threads 16 || { echo "download of $DB FAILED"; continue; }; fi
done
FMT="query,target,evalue,bits,alntmscore,qtmscore,ttmscore,lddt,prob,fident,qstart,qend,tstart,tend,qcov,tcov,alnlen,taxname"
for Q in q/*.pdb; do
  QN=$(basename $Q .pdb)
  for N in PDB Alphafold_Swiss-Prot; do
    [ -f db/$N.dbtype ] || continue
    O=out_sens/${QN}__${N}.tsv; [ -s $O ] && continue
    $FS easy-search $Q db/$N $O tmp/$QN-$N --threads 16 -e 1e6 -s 9.5 --max-seqs 100000 --alignment-type 1 --tmscore-threshold 0.0 --format-output "$FMT" >/dev/null 2>&1 \
      && echo "[$(date +%T)] done $QN $N $(wc -l < $O) hits" || echo "[$(date +%T)] FAILED $QN $N"
  done
done
echo "ALL DONE $(date)"
