#!/bin/bash
#SBATCH -p icelake-himem
#SBATCH -A YOUR_CPU_ACCOUNT
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 36
#SBATCH -t 12:00:00
#SBATCH -J genotype
#SBATCH -e ./logs/genotype.%A.e
#SBATCH -o ./logs/genotype.%A.o
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your-email@example.com

set -eo pipefail

mkdir -p ./logs

echo "Submission node: $SLURM_SUBMIT_HOST"
echo "Execution node: $(hostname)"

start_time=$(date +%s)
echo "Job started at: $(date)"

. /etc/profile.d/modules.sh                # Leave this line (enables the module command)
module purge                               # Removes all modules still loaded
module load rhel8/default-icl

eval "$(conda shell.bash hook)"
conda activate mudata

python match_genotypes.py

# --- timing end ---
end_time=$(date +%s)
echo "Job completed at: $(date)"

duration=$((end_time - start_time))
echo "Duration (seconds): $duration"
echo "Duration (hh:mm:ss): $(printf '%02d:%02d:%02d\n' $((duration/3600)) $((duration%3600/60)) $((duration%60)))"