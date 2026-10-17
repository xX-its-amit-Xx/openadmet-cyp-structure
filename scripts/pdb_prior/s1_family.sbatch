#!/bin/bash
#SBATCH --job-name=pdbprior_s1
#SBATCH --partition=short
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=04:00:00
#SBATCH --output=/scratch/shenoy.am/pdbprior/logs/s1_%j.log
# Step 1: 30% receptor-identity clusters (for weighting) + >=30% identity hits to the PXR LBD and CYP3A4.
set -e
cd /scratch/shenoy.am/pdbprior
export TMPDIR=/scratch/shenoy.am/pdbprior/tmp
M=tools/mmseqs/bin/mmseqs
mkdir -p mm logs
$M easy-cluster uniq_seqs.fasta mm/clu mm/tmp_clu --min-seq-id 0.3 -c 0.8 --cov-mode 1 --threads 16 -v 1
# family hits: identity >= 0.30, alignment covering >= 50% of the QUERY, e-value 1e-3
$M easy-search fam/queries.fasta uniq_seqs.fasta mm/fam_hits.m8 mm/tmp_fam --min-seq-id 0.3 -c 0.5 --cov-mode 2 -e 1e-3 -s 7.5 --max-seqs 100000 --threads 16 \
   --format-output query,target,pident,qcov,tcov,evalue -v 1
echo done
