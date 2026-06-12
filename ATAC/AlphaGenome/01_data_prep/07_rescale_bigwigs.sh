#!/bin/bash
#SBATCH -p icelake-himem
#SBATCH -A YOUR_CPU_ACCOUNT
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem=32G
#SBATCH -t 2:00:00
#SBATCH -J ag_rescale
#SBATCH -o /path/to/home/slurm-ag_rescale-%A_%a.out
#SBATCH -e /path/to/home/slurm-ag_rescale-%A_%a.err
#SBATCH --array=0-64%16

set -euo pipefail

BASE=/path/to/data/project/hypersampling/alphagenome
SCRIPT="$BASE/scripts/make_scaled_bigwigs_allCS.sh"
LIST="$BASE/heart_ag/allCS_cell_states.txt"

state=$(sed -n "$((SLURM_ARRAY_TASK_ID + 1))p" "$LIST")
[[ -n "$state" ]] || { echo "Empty state for task $SLURM_ARRAY_TASK_ID" >&2; exit 1; }

echo "Task $SLURM_ARRAY_TASK_ID -> $state"
bash "$SCRIPT" "$state"
