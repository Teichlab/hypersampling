#!/bin/bash
#SBATCH -J 030_prep_inputs
#SBATCH -p icelake-himem
#SBATCH -A YOUR_CPU_ACCOUNT
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH -t 2:00:00
#SBATCH -e logs/%x-%j.err
#SBATCH -o logs/%x-%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your-email@example.com

# ==============================================================================
# 030_prep_inputs.sh — Generate chromosome splits and GC-matched negatives
# ==============================================================================
# By default uses CELL_TYPE from config.sh.
# To prep for the bias cell type:
#   sbatch 030_prep_inputs.sh --bias

set -euo pipefail
source config.sh

if [[ "${1:-}" == "--bias" ]]; then
  CELL_TYPE="${BIAS_CELL_TYPE}"
  CELL_TYPE_KEY="${BIAS_CELL_TYPE_KEY}"
  BASE_DIR="./results/${CELL_TYPE_KEY}/${CELL_TYPE}"
  FORMATTED_PEAKS="${BASE_DIR}/peaks/${CELL_TYPE}__peaks_formatted.narrowPeak"
  SPLITS_DIR="${BASE_DIR}/splits"
  NEGATIVES_DIR="${BASE_DIR}/negatives"
fi

mkdir -p logs ${SPLITS_DIR} ${NEGATIVES_DIR}

eval "$(conda shell.bash hook)"
conda activate ${CONDA_ENV}

job_header

all_done=true
for fold in {0..4}; do
  if [[ ! -f "${NEGATIVES_DIR}/fold_${fold}/output_negatives.bed" ]]; then
    all_done=false
    break
  fi
done

if [[ "${all_done}" == true ]]; then
  echo "All splits and negatives already exist. Skipping."
  job_footer
  exit 0
fi

echo "Generating chromosome splits..."

chrombpnet prep splits -c ${CHROMSIZES} \
  --test-chroms chr1 chr3 chr6 \
  --valid-chroms chr8 chr20 \
  -op ${SPLITS_DIR}/fold_0

chrombpnet prep splits -c ${CHROMSIZES} \
  --test-chroms chr2 chr8 chr9 chr16 \
  --valid-chroms chr12 chr17 \
  -op ${SPLITS_DIR}/fold_1

chrombpnet prep splits -c ${CHROMSIZES} \
  --test-chroms chr4 chr11 chr12 chr15 chrY \
  --valid-chroms chr22 chr7 \
  -op ${SPLITS_DIR}/fold_2

chrombpnet prep splits -c ${CHROMSIZES} \
  --test-chroms chr5 chr10 chr14 chr18 chr20 chr22 \
  --valid-chroms chr6 chr21 \
  -op ${SPLITS_DIR}/fold_3

chrombpnet prep splits -c ${CHROMSIZES} \
  --test-chroms chr7 chr13 chr17 chr19 chr21 chrX \
  --valid-chroms chr10 chr18 \
  -op ${SPLITS_DIR}/fold_4

echo "Splits created."

echo "Generating GC-matched negatives..."

for fold in {0..4}; do
  fold_name="fold_${fold}"
  fold_out="${NEGATIVES_DIR}/${fold_name}"
  mkdir -p ${fold_out}

  if [[ -f "${fold_out}/output_negatives.bed" ]]; then
    echo "  ${fold_name}: already exists, skipping."
    continue
  fi

  echo "  ${fold_name}..."
  chrombpnet prep nonpeaks \
    --genome ${REF_FASTA} \
    --chrom-sizes ${CHROMSIZES} \
    --blacklist-regions ${BLACKLIST} \
    --peaks ${FORMATTED_PEAKS} \
    --inputlen 2114 \
    --stride 1000 \
    --output-prefix ${fold_out}/output \
    --chr-fold-path ${SPLITS_DIR}/${fold_name}.json
done

job_footer