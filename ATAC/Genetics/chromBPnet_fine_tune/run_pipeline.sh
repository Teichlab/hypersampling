#!/bin/bash
# ==============================================================================
# run_pipeline.sh — Submit the full ChromBPNet pipeline with SLURM dependencies
# ==============================================================================
# Usage:
#   bash run_pipeline.sh                # full pipeline from scratch
#   bash run_pipeline.sh --from 050     # resume from step 050
#   bash run_pipeline.sh --skip-bias    # skip bias cell type prep (already done)
#   bash run_pipeline.sh --skip-bias --after 12345  # start after external job
#
# Environment variables (optional, override config.sh defaults):
#   CELL_TYPE, CELL_TYPE_KEY, BIAS_CELL_TYPE, BIAS_CELL_TYPE_KEY

set -euo pipefail
source config.sh

mkdir -p logs

FROM_STEP=010
SKIP_BIAS=false
AFTER_JOB=""

while [[ $# -gt 0 ]]; do
  case $1 in
    --from) FROM_STEP=$(echo "$2" | sed 's/[^0-9]//g'); shift 2 ;;
    --skip-bias) SKIP_BIAS=true; shift ;;
    --after) AFTER_JOB="$2"; shift 2 ;;
    *) echo "Unknown option: $1"; exit 1 ;;
  esac
done

# Force base-10 (080 is invalid octal, which breaks [[ ]])
FROM_STEP=$((10#${FROM_STEP}))

# ── Snapshot config for reproducibility ──
SNAPSHOT_DIR="${BASE_DIR}/configs"
mkdir -p "${SNAPSHOT_DIR}"
SNAPSHOT_DATE=$(date +%Y-%m-%d)
SNAPSHOT="${SNAPSHOT_DIR}/${SNAPSHOT_DATE}.config.sh"
if [[ -f "${SNAPSHOT}" ]]; then
  SNAPSHOT="${SNAPSHOT_DIR}/${SNAPSHOT_DATE}.$(date +%H%M%S).config.sh"
fi
# Snapshot the effective config (with env overrides resolved)
cat > "${SNAPSHOT}" << CFGEOF
# Auto-generated config snapshot — $(date)
CELL_TYPE="${CELL_TYPE}"
CELL_TYPE_KEY="${CELL_TYPE_KEY}"
BIAS_CELL_TYPE="${BIAS_CELL_TYPE}"
BIAS_CELL_TYPE_KEY="${BIAS_CELL_TYPE_KEY}"
CFGEOF
echo "Config snapshot saved to ${SNAPSHOT}"

echo "=============================================="
echo "ChromBPNet pipeline submission"
echo "Cell type:       ${CELL_TYPE} (${CELL_TYPE_KEY})"
echo "Bias cell type:  ${BIAS_CELL_TYPE} (${BIAS_CELL_TYPE_KEY})"
echo "Base dir:        ${BASE_DIR}"
echo "Bias dir:        ${BIAS_DIR}"
echo "Starting:        step ${FROM_STEP}"
echo "Skip bias prep:  ${SKIP_BIAS}"
echo "After job:       ${AFTER_JOB:-none}"
echo "Config snapshot: ${SNAPSHOT}"
echo "=============================================="

submit() {
  local script=$1
  local dep=$2
  local args=${3:-}

  # --export=ALL propagates CELL_TYPE etc. into the SLURM job environment
  local sbatch_flags="--export=ALL"

  if [[ -n "${dep}" ]]; then
    sbatch_flags="${sbatch_flags} --dependency=afterok:${dep}"
  fi

  local jid=$(sbatch ${sbatch_flags} ${script} ${args} | awk '{print $4}')

  echo "  Submitted ${script} ${args} -> job ${jid}" >&2
  echo ${jid}
}

# Start the dependency chain from an external job if provided
PREV="${AFTER_JOB}"

# ==============================================================================
# PHASE 1: Prep bias cell type (010-030 with --bias flag)
# ==============================================================================

if [[ "${SKIP_BIAS}" == false && ${FROM_STEP} -le 40 ]]; then

  if [[ -f "${BIAS_DIR}/models/bias.h5" ]]; then
    echo ""
    echo "Bias model already exists at ${BIAS_DIR}/models/bias.h5"
    echo "Skipping bias cell type prep and training."
  else
    echo ""
    echo "=== Phase 1: Prepare bias cell type (${BIAS_CELL_TYPE}) ==="

    echo ""
    echo "Step 010-bias: Extract fragments for ${BIAS_CELL_TYPE}"
    JOB_010B=$(submit 010_make_fragments.sh "${PREV}" "--bias")
    PREV=${JOB_010B}

    echo ""
    echo "Step 020-bias: Call peaks for ${BIAS_CELL_TYPE}"
    JOB_020B=$(submit 020_call_peaks.sh "${PREV}" "--bias")
    PREV=${JOB_020B}

    echo ""
    echo "Step 030-bias: Prep inputs for ${BIAS_CELL_TYPE}"
    JOB_030B=$(submit 030_prep_inputs.sh "${PREV}" "--bias")
    PREV=${JOB_030B}

    echo ""
    echo "Step 040: Train bias model on ${BIAS_CELL_TYPE}"
    JOB_040=$(submit 040_train_bias_model.sh "${PREV}")
    PREV=${JOB_040}
  fi

fi

# ==============================================================================
# PHASE 2: Prep and train target cell type
# ==============================================================================

echo ""
echo "=== Phase 2: Train ChromBPNet for ${CELL_TYPE} ==="

# ── 010: Extract fragments ──
if [[ ${FROM_STEP} -le 10 ]]; then
  echo ""
  echo "Step 010: Extract fragments for ${CELL_TYPE}"
  JOB_010=$(submit 010_make_fragments.sh "${PREV}")
  PREV=${JOB_010}
fi

# ── 020: Call peaks ──
if [[ ${FROM_STEP} -le 20 ]]; then
  echo ""
  echo "Step 020: Call peaks for ${CELL_TYPE}"
  JOB_020=$(submit 020_call_peaks.sh "${PREV}")
  PREV=${JOB_020}
fi

# ── 030: Prep inputs ──
if [[ ${FROM_STEP} -le 30 ]]; then
  echo ""
  echo "Step 030: Prep inputs for ${CELL_TYPE}"
  JOB_030=$(submit 030_prep_inputs.sh "${PREV}")
  PREV=${JOB_030}
fi

# ── 050: Train ChromBPNet (5 folds in parallel) ──
if [[ ${FROM_STEP} -le 50 ]]; then
  echo ""
  echo "Step 050: Train ChromBPNet (5 folds)"
  FOLD_JOBS=""
  for fold in {0..4}; do
    JOB=$(submit 050_train_chrombpnet.sh "${PREV}" "${fold}")
    FOLD_JOBS="${FOLD_JOBS}:${JOB}"
  done
  FOLD_JOBS=${FOLD_JOBS#:}
  PREV=${FOLD_JOBS}
fi

# ── 060: Contribution scores (5 folds in parallel) ──
if [[ ${FROM_STEP} -le 60 ]]; then
  echo ""
  echo "Step 060: Contribution scores (5 folds)"
  CONTRIB_JOBS=""
  for fold in {0..4}; do
    JOB=$(submit 060_get_contribs.sh "${PREV}" "${fold}")
    CONTRIB_JOBS="${CONTRIB_JOBS}:${JOB}"
  done
  CONTRIB_JOBS=${CONTRIB_JOBS#:}
  PREV=${CONTRIB_JOBS}
fi

# ── 070: MoDISco ──
if [[ ${FROM_STEP} -le 70 ]]; then
  echo ""
  echo "Step 070: TF-MoDISco"
  JOB_070=$(submit 070_modisco.sh "${PREV}")
  PREV=${JOB_070}
fi

# ── 080: MoDISco report (TOMTOM vs JASPAR) ──
if [[ ${FROM_STEP} -le 80 ]]; then
  echo ""
  echo "Step 080: MoDISco report"
  JOB_080=$(submit 080_modisco_report.sh "${PREV}")
fi

echo ""
echo "=============================================="
echo "All jobs submitted for ${CELL_TYPE}."
echo "Monitor with: squeue -u \$USER"
echo "=============================================="
