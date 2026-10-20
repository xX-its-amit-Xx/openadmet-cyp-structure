#!/bin/bash
#SBATCH --job-name=be2-install
#SBATCH --partition=short
#SBATCH --time=01:00:00
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --output=/scratch/shenoy.am/engines/bioemu2/install-%j.log
# Login node SIGKILLs venv creation (memory cgroup); install from a short-partition job through the cluster proxy.
export http_proxy=http://10.99.0.130:3128 https_proxy=http://10.99.0.130:3128 HTTP_PROXY=http://10.99.0.130:3128 HTTPS_PROXY=http://10.99.0.130:3128
bash /scratch/shenoy.am/engines/bioemu2/install.sh
