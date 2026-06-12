#!/bin/bash
#SBATCH -J 060_contribs
#SBATCH -p ampere
#SBATCH -A YOUR_GPU_ACCOUNT
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -t 18:00:00
#SBATCH --gres=gpu:1
#SBATCH -e logs/%x-%j.err
#SBATCH -o logs/%x-%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your-email@example.com

# ==============================================================================
# 060_get_contribs.sh — Compute DeepSHAP contribution scores per fold
# ==============================================================================
# Usage: for fold in {0..4}; do sbatch 060_get_contribs.sh $fold; done

set -euo pipefail
source config.sh
mkdir -p logs

eval "$(conda shell.bash hook)"
conda activate ${CONDA_ENV}

export LD_LIBRARY_PATH=${CONDA_PREFIX}/lib:${LD_LIBRARY_PATH:-}
export HDF5_PLUGIN_PATH=${CONDA_PREFIX}/lib/hdf5/plugin
export PYTHONUNBUFFERED=1

FOLD=${1:-0}
FOLD_NAME="fold_${FOLD}"
MODEL_FILE="${MODELS_DIR}/${FOLD_NAME}/models/chrombpnet_nobias.h5"
FOLD_CONTRIBS="${CONTRIBS_DIR}/${FOLD_NAME}"
mkdir -p ${FOLD_CONTRIBS}

OUT_PREFIX="${FOLD_CONTRIBS}/peaks_shap"

# ── Skip if output already exists and looks complete ──
COUNTS_FILE="${OUT_PREFIX}.counts_scores.h5"
MIN_BYTES=$((3 * 1024 * 1024 * 1024))  # 3 GB

if [[ -f "${COUNTS_FILE}" ]]; then
  FILE_SIZE=$(stat --format=%s "${COUNTS_FILE}")
  if [[ ${FILE_SIZE} -ge ${MIN_BYTES} ]]; then
    echo "Output already exists and looks complete ($(numfmt --to=iec ${FILE_SIZE})): ${COUNTS_FILE}"
    echo "Skipping fold ${FOLD}."
    exit 0
  else
    echo "Output exists but is only $(numfmt --to=iec ${FILE_SIZE}) — likely corrupt. Removing and rerunning."
    rm -f "${COUNTS_FILE}"
  fi
fi

# ── Cap the number of peaks to keep runtime manageable ──
TOTAL_PEAKS=$(wc -l < "${FORMATTED_PEAKS}")

if [[ ${TOTAL_PEAKS} -gt ${MAX_PEAKS} ]]; then
  REGIONS_FILE="${FOLD_CONTRIBS}/top_peaks.narrowPeak"
  set +o pipefail
  sort -k8,8gr "${FORMATTED_PEAKS}" | head -n ${MAX_PEAKS} > "${REGIONS_FILE}"
  set -o pipefail
  echo "Capped peaks: ${TOTAL_PEAKS} → ${MAX_PEAKS} (by -log10 pvalue)"
else
  REGIONS_FILE="${FORMATTED_PEAKS}"
  echo "Peak count (${TOTAL_PEAKS}) within cap (${MAX_PEAKS}), using all"
fi

job_header
echo "Fold:    ${FOLD_NAME}"
echo "Model:   ${MODEL_FILE}"
echo "Regions: ${REGIONS_FILE} ($(wc -l < ${REGIONS_FILE}) peaks)"
echo "Output:  ${OUT_PREFIX}"



chrombpnet contribs_bw \
  --genome ${REF_FASTA} \
  --regions ${REGIONS_FILE} \
  --model-h5 ${MODEL_FILE} \
  --output-prefix ${OUT_PREFIX} \
  --chrom-sizes ${CHROMSIZES}

job_footer
