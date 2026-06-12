#!/usr/bin/env bash
#BSUB -G team
#BSUB -q gpu-normal
#BSUB -M40000
#BSUB -R "select[mem>40000] rusage[mem=40000] span[hosts=1]"
#BSUB -gpu "mode=shared:j_exclusive=yes:gmem=8000:num=1"
#BSUB -n 1
#BSUB -o ./logs/add_latents.%I.out
#BSUB -e ./logs/add_latents.%I.err

# Activate the conda environment
source /path/to/data/miniconda3/etc/profile.d/conda.sh
conda activate rapids_env

mkdir executed_notebooks
mkdir logs

papermill /path/to/data/projects/hypersampling/code/hypersampling_heart/analysis/RNA/additional_multiome_May2024/13_add_latent_space_to_cell_type_objects.ipynb /path/to/data/projects/hypersampling/code/hypersampling_heart/analysis/RNA/additional_multiome_May2024/executed_notebooks/13_add_latent_space_to_cell_type_objects_out.ipynb