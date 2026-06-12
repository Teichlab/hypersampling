#!/bin/bash
#SBATCH -J 010_make_fragments
#SBATCH -p icelake-himem
#SBATCH -A YOUR_CPU_ACCOUNT
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH -t 6:00:00
#SBATCH --mem=64G
#SBATCH -e logs/%x-%j.err
#SBATCH -o logs/%x-%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your-email@example.com

# ==============================================================================
# 010_make_fragments.sh — Extract pseudobulk fragments from ArchR project
# ==============================================================================
# By default uses CELL_TYPE from config.sh.
# To extract for the bias cell type instead:
#   sbatch 010_make_fragments.sh --bias

set -euo pipefail
source config.sh

# If --bias flag, override to bias cell type
if [[ "${1:-}" == "--bias" ]]; then
  CELL_TYPE="${BIAS_CELL_TYPE}"
  CELL_TYPE_KEY="${BIAS_CELL_TYPE_KEY}"
  BASE_DIR="./results/${CELL_TYPE_KEY}/${CELL_TYPE}"
  FRAG_FILE="${BASE_DIR}/${CELL_TYPE}__sorted.tsv"
fi

export CELL_TYPE CELL_TYPE_KEY BASE_DIR ARCHR_PROJECT
mkdir -p logs ${BASE_DIR}

eval "$(conda shell.bash hook)"
conda activate ${CONDA_ENV_ARCHR}

job_header
echo "Output: ${FRAG_FILE}"

if [[ -f "${FRAG_FILE}" ]]; then
  size=$(du -h ${FRAG_FILE} | cut -f1)
  echo "Fragment file already exists: ${FRAG_FILE} (${size}). Skipping."
  job_footer
  exit 0
fi

# Run ArchR script to make fragment files
Rscript 010_make_fragments.R

if [[ -f "${FRAG_FILE}" ]]; then
  size=$(du -h ${FRAG_FILE} | cut -f1)
  echo "Success: ${FRAG_FILE} (${size})"
  echo "First line: $(head -1 ${FRAG_FILE})"
else
  echo "ERROR: Fragment file not created at ${FRAG_FILE}"
  exit 1
fi

# Pre-subsample for model training (avoids race condition when 050 folds run in parallel)
SUBSAMPLED_FILE="${FRAG_FILE%.tsv}__subsampled.tsv"
if [[ ! -f "${SUBSAMPLED_FILE}" ]]; then
  subsample_fragments "${FRAG_FILE}" ${MODEL_FRAG_CAP} "Model fragments" > /dev/null
else
  echo "Subsampled file already exists: ${SUBSAMPLED_FILE}"
fi

job_footer