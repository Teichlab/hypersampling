#!/bin/bash
#SBATCH -J 080_modisco_report
#SBATCH -p icelake-himem
#SBATCH -A YOUR_CPU_ACCOUNT
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH -t 1:00:00
#SBATCH -e logs/%x-%j.err
#SBATCH -o logs/%x-%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your-email@example.com

# ==============================================================================
# 080_modisco_report.sh — Generate MoDISco HTML report with TOMTOM matches
# ==============================================================================
# Runs `modisco report` to match de novo patterns against JASPAR and produce
# an interactive HTML report with TF annotations.
#
# Requires: modisco_results.h5 from step 070
#           JASPAR motif database (set JASPAR_MEME in config.sh)

set -euo pipefail
source config.sh

mkdir -p logs

eval "$(conda shell.bash hook)"
conda activate ${CONDA_ENV}

export PYTHONUNBUFFERED=1

job_header

REPORT_DIR="${MODISCO_DIR}/report"
mkdir -p "${REPORT_DIR}"

H5_FILE="${MODISCO_DIR}/modisco_results.h5"

if [[ ! -f "${H5_FILE}" ]]; then
  echo "ERROR: modisco_results.h5 not found at ${H5_FILE}"
  echo "Run step 070 first."
  exit 1
fi

if [[ ! -f "${JASPAR_MEME}" ]]; then
  echo "ERROR: JASPAR motif database not found at ${JASPAR_MEME}"
  echo "Download from: https://jaspar.elixir.no/download/data/2024/CORE/JASPAR2024_CORE_vertebrates_non-redundant_pfms_meme.txt"
  echo "Then set JASPAR_MEME in config.sh"
  exit 1
fi

echo "MoDISco results: ${H5_FILE}"
echo "JASPAR database: ${JASPAR_MEME}"
echo "Report output:   ${REPORT_DIR}"
echo ""

modisco report \
  -i "${H5_FILE}" \
  -o "${REPORT_DIR}" \
  -m "${JASPAR_MEME}"

echo ""
echo "Report generated: ${REPORT_DIR}"

job_footer
