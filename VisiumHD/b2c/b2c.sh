#!/bin/bash
#SBATCH -p sapphire
#SBATCH -A YOUR_CPU_ACCOUNT
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH -t 1:00:00
#SBATCH -J b2c
#SBATCH -e ./logs/b2c/b2c.%A.e
#SBATCH -o ./logs/b2c/b2c.%A.o
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your-email@example.com

eval "$(conda shell.bash hook)"
conda activate bin2cell

module load parallel/20240922
mkdir -p ./logs/b2c
parallel -j1 --result './logs/b2c/cmd{#}' < commands.txt
