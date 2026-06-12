#!/bin/bash
#SBATCH -p icelake-himem
#SBATCH -A YOUR_CPU_ACCOUNT
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 76
#SBATCH -t 24:00:00
#SBATCH -J atac_bg_5Apr
#SBATCH -o /path/to/home/slurm-atac_bg_5Apr-%j.out
#SBATCH -e /path/to/home/slurm-atac_bg_5Apr-%j.err

set -eo pipefail

eval "$(conda shell.bash hook)"
conda activate snapatac_scooby

echo "=== Export ATAC bedGraphs (v3, 5Apr26 ag_shift) ==="
python /path/to/data/project/hypersampling/alphagenome/scripts/export_atac_bedgraphs_v3.py

echo "=== DONE ==="
