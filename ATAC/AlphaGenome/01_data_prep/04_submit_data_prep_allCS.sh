#!/bin/bash
#SBATCH -p icelake-himem
#SBATCH -A YOUR_CPU_ACCOUNT
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 16
#SBATCH -t 12:00:00
#SBATCH -J allCS_prep
#SBATCH -o /path/to/home/slurm-allCS_prep-%j.out
#SBATCH -e /path/to/home/slurm-allCS_prep-%j.err

set -eo pipefail

eval "$(conda shell.bash hook)"
conda activate heart_ag

echo "=== All cell state 007 prep: bedGraph->bigWig + track metadata ==="
python /path/to/data/project/hypersampling/alphagenome/scripts/007_heart_allCS_prepare.py

echo "=== DONE ==="
