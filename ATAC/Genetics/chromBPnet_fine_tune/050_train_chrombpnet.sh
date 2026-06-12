#!/bin/bash
#SBATCH -J 050_train_chrombpnet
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
# 050_train_chrombpnet.sh — Train ChromBPNet accessibility models (5-fold CV)
# ==============================================================================
# Usage: for fold in {0..4}; do sbatch 050_train_chrombpnet.sh $fold; done
# Uses CELL_TYPE fragments/peaks but shared bias model from BIAS_CELL_TYPE.
# Subsamples fragments to MODEL_FRAG_CAP if needed.
#
# All chrombpnet output is written to node-local scratch (/tmp) to avoid
# transient RFS network filesystem I/O errors during heavy HDF5 writes,
# then copied back to the project filesystem on success.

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
BIAS_MODEL="${BIAS_DIR}/models/bias.h5"
FOLD_OUT="${MODELS_DIR}/${FOLD_NAME}"

job_header

nvidia-smi

echo "Fold:          ${FOLD_NAME}"
echo "Cell type:     ${CELL_TYPE}"
echo "Bias model:    ${BIAS_MODEL} (from ${BIAS_CELL_TYPE})"
echo "Fragment cap:  ${MODEL_FRAG_CAP}"

if [[ ! -f "${BIAS_MODEL}" ]]; then
  echo "ERROR: Bias model not found at ${BIAS_MODEL}"
  echo "Run 040 first."
  exit 1
fi

if [[ -f "${FOLD_OUT}/models/chrombpnet.h5" ]]; then
  echo "Model already exists: ${FOLD_OUT}/models/chrombpnet.h5. Skipping ${FOLD_NAME}."
  job_footer
  exit 0
fi

# --- Set up node-local scratch ---
LOCAL_DIR="/tmp/${SLURM_JOB_ID}/${FOLD_NAME}"
mkdir -p ${LOCAL_DIR}
export TMPDIR=${LOCAL_DIR}/tmp
mkdir -p ${TMPDIR}

# Clean up local scratch on exit (success or failure)
cleanup() {
  echo "Cleaning up local scratch: ${LOCAL_DIR}"
  rm -rf "/tmp/${SLURM_JOB_ID}"
}
trap cleanup EXIT

echo "Local scratch:   ${LOCAL_DIR}"

# --- Prepare fragment symlink in local scratch ---
# Use pre-subsampled file from 010 if it exists, otherwise use full file.
SUBSAMPLED_FILE="${FRAG_FILE%.tsv}__subsampled.tsv"
if [[ -f "${SUBSAMPLED_FILE}" ]]; then
  FRAG_SOURCE="${SUBSAMPLED_FILE}"
else
  FRAG_SOURCE="${FRAG_FILE}"
fi
FRAG_TO_USE="${LOCAL_DIR}/${CELL_TYPE}__fragments.tsv"
ln -sf $(realpath ${FRAG_SOURCE}) ${FRAG_TO_USE}
echo "Using fragments: ${FRAG_TO_USE} -> ${FRAG_SOURCE}"
echo "Peaks:           ${FORMATTED_PEAKS}"
echo "Output (local):  ${LOCAL_DIR}"
echo "Output (final):  ${FOLD_OUT}"

# Clean any partial previous run on the network filesystem
rm -rf ${FOLD_OUT}/logs ${FOLD_OUT}/models ${FOLD_OUT}/evaluation ${FOLD_OUT}/auxiliary

# --- Run chrombpnet on local scratch ---
chrombpnet pipeline \
  --genome ${REF_FASTA} \
  --input-fragment-file ${FRAG_TO_USE} \
  --chrom-sizes ${CHROMSIZES} \
  --peaks ${FORMATTED_PEAKS} \
  --nonpeaks ${NEGATIVES_DIR}/${FOLD_NAME}/output_negatives.bed \
  --chr-fold-path ${SPLITS_DIR}/${FOLD_NAME}.json \
  --bias-model-path ${BIAS_MODEL} \
  --output-dir ${LOCAL_DIR} \
  --data-type ATAC

echo "ChromBPNet pipeline completed on local scratch."

# --- Copy results back to network filesystem ---
echo "Copying results to ${FOLD_OUT} ..."
mkdir -p ${FOLD_OUT}
rsync -a --info=progress2 ${LOCAL_DIR}/ ${FOLD_OUT}/

# Remove the fragment symlink from the copied output (it's a dead link on RFS)
rm -f ${FOLD_OUT}/${CELL_TYPE}__fragments.tsv

echo "Model saved to: ${FOLD_OUT}/models/chrombpnet.h5"

job_footer
