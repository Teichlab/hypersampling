#!/bin/bash
#SBATCH -J 040_bias_model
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
# 040_train_bias_model.sh — Train Tn5 enzymatic bias model
# ==============================================================================
# Trained once on BIAS_CELL_TYPE (deepest cell type), reused for all others.
# Requires 010-030 to have been run for BIAS_CELL_TYPE first.
# Subsamples fragments to BIAS_FRAG_CAP if needed.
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

job_header

nvidia-smi

# Use bias cell type paths
BIAS_FRAG="${BIAS_BASE}/${BIAS_CELL_TYPE}__sorted.tsv"
BIAS_PEAKS="${BIAS_BASE}/peaks/${BIAS_CELL_TYPE}__peaks_formatted.narrowPeak"
BIAS_SPLITS="${BIAS_BASE}/splits"
BIAS_NEGATIVES="${BIAS_BASE}/negatives"
FOLD="fold_0"

echo "Bias cell type:     ${BIAS_CELL_TYPE}"
echo "Bias cell type key: ${BIAS_CELL_TYPE_KEY}"
echo "Bias output:        ${BIAS_DIR}"
echo "Fragment cap:       ${BIAS_FRAG_CAP}"

if [[ -f "${BIAS_DIR}/models/bias.h5" ]]; then
  echo "Bias model already exists: ${BIAS_DIR}/models/bias.h5. Skipping."
  job_footer
  exit 0
fi

# Verify inputs exist
for f in "${BIAS_FRAG}" "${BIAS_PEAKS}" "${BIAS_NEGATIVES}/${FOLD}/output_negatives.bed" "${BIAS_SPLITS}/${FOLD}.json"; do
  if [[ ! -f "${f}" ]]; then
    echo "ERROR: Required input missing: ${f}"
    echo "Run 010-030 with --bias for ${BIAS_CELL_TYPE} first."
    exit 1
  fi
done

# Subsample if needed
FRAG_TO_USE=$(subsample_fragments "${BIAS_FRAG}" ${BIAS_FRAG_CAP} "Bias fragments")
echo "Using fragments:    ${FRAG_TO_USE}"

# --- Set up node-local scratch ---
LOCAL_DIR="/tmp/${SLURM_JOB_ID}/bias"
mkdir -p ${LOCAL_DIR}
export TMPDIR=${LOCAL_DIR}/tmp
mkdir -p ${TMPDIR}

# Clean up local scratch on exit (success or failure)
cleanup() {
  echo "Cleaning up local scratch: ${LOCAL_DIR}"
  rm -rf "/tmp/${SLURM_JOB_ID}"
}
trap cleanup EXIT

echo "Local scratch:      ${LOCAL_DIR}"

# Clean any partial previous run on the network filesystem
rm -rf ${BIAS_DIR}/logs ${BIAS_DIR}/models ${BIAS_DIR}/evaluation ${BIAS_DIR}/auxiliary

# --- Run chrombpnet on local scratch ---
chrombpnet bias pipeline \
  --genome ${REF_FASTA} \
  --input-fragment-file ${FRAG_TO_USE} \
  --peaks ${BIAS_PEAKS} \
  --nonpeaks ${BIAS_NEGATIVES}/${FOLD}/output_negatives.bed \
  --chr-fold-path ${BIAS_SPLITS}/${FOLD}.json \
  --bias-threshold-factor 0.4 \
  --output-dir ${LOCAL_DIR} \
  --chrom-sizes ${CHROMSIZES} \
  --data-type ATAC

echo "Bias pipeline completed on local scratch."

# --- Copy results back to network filesystem ---
echo "Copying results to ${BIAS_DIR} ..."
mkdir -p ${BIAS_DIR}
rsync -a --info=progress2 ${LOCAL_DIR}/ ${BIAS_DIR}/

# Clean up subsampled file
rm -f ${BIAS_BASE}/${BIAS_CELL_TYPE}__subsampled.tsv

echo "Bias model saved to: ${BIAS_DIR}/models/bias.h5"

job_footer
