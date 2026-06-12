#!/bin/bash
#SBATCH -p icelake-himem
#SBATCH -A YOUR_CPU_ACCOUNT
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 8
#SBATCH -t 2:00:00
#SBATCH -J nuclei
#SBATCH -e ./logs/040_make_nuclei_adata/040_make_nuclei_adata.%A.e
#SBATCH -o ./logs/040_make_nuclei_adata/040_make_nuclei_adata.%A.o
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your-email@example.com

. /etc/profile.d/modules.sh                # Leave this line (enables the module command)
module purge                               # Removes all modules still loaded
module load rhel8/default-icl              # REQUIRED - loads the basic environment

mkdir -p ./logs/040_make_nuclei_adata

eval "$(conda shell.bash hook)"
conda activate cellpose

python 040_make_nuclei_adata.py

echo "=== SLURM usage summary ==="
echo "sacct -j $SLURM_JOB_ID --format=JobID,JobName,Elapsed,MaxRSS,TotalCPU,State"
echo "Note: check .batch or step rows for the real MaxRSS value"
