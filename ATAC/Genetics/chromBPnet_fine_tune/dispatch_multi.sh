#!/bin/bash
# ==============================================================================
# dispatch_multi.sh — Submit ChromBPNet pipelines for multiple cell types
# ==============================================================================
# Groups cell types by their bias model. For each group:
#   1. Trains the bias model once (010-030 --bias, then 040)
#   2. Fans out all cell types in the group in parallel (010-080 each)
#
# Usage:
#   bash dispatch_multi.sh                          # all cell types in cell_types.tsv
#   bash dispatch_multi.sh --file my_types.tsv      # custom manifest
#   bash dispatch_multi.sh --from 050               # resume all cell types from step 050
#   bash dispatch_multi.sh --dry-run                # show what would be submitted
#
# Each cell type's full pipeline runs independently (no cross-cell-type
# dependencies), but all cell types in a bias group wait for the shared
# bias model before starting step 050 (training).
#
# The --from flag is passed through to run_pipeline.sh for each cell type.

set -euo pipefail

# ── Log everything to file AND terminal ──
mkdir -p logs
DISPATCH_LOG="logs/dispatch_$(date +%Y-%m-%d_%H%M%S).log"
exec > >(tee -a "${DISPATCH_LOG}") 2>&1
echo "Logging to: ${DISPATCH_LOG}"

CELL_TYPES_FILE="cell_types.tsv"
FROM_FLAG=""
DRY_RUN=false

while [[ $# -gt 0 ]]; do
  case $1 in
    --file) CELL_TYPES_FILE="$2"; shift 2 ;;
    --from) FROM_FLAG="--from $2"; shift 2 ;;
    --dry-run) DRY_RUN=true; shift ;;
    *) echo "Unknown option: $1"; exit 1 ;;
  esac
done

if [[ ! -f "${CELL_TYPES_FILE}" ]]; then
  echo "ERROR: Cell types file not found: ${CELL_TYPES_FILE}"
  echo "Create it with columns: CELL_TYPE  CELL_TYPE_KEY  BIAS_CELL_TYPE  BIAS_CELL_TYPE_KEY"
  exit 1
fi

# ── Read cell types into arrays ──
CT_NAMES=()
CT_KEYS=()
BIAS_NAMES=()
BIAS_KEYS=()

while IFS=$'\t' read -r ct ct_key bias_ct bias_key; do
  [[ "${ct}" =~ ^#.*$ || -z "${ct}" ]] && continue
  CT_NAMES+=("${ct}")
  CT_KEYS+=("${ct_key}")
  BIAS_NAMES+=("${bias_ct}")
  BIAS_KEYS+=("${bias_key}")
done < "${CELL_TYPES_FILE}"

N=${#CT_NAMES[@]}
echo "=============================================="
echo "ChromBPNet multi-cell-type dispatch"
echo "Manifest:    ${CELL_TYPES_FILE}"
echo "Cell types:  ${N}"
echo "Resume from: ${FROM_FLAG:-010 (start)}"
echo "Dry run:     ${DRY_RUN}"
echo "=============================================="

# ── Identify unique bias groups ──
# Each unique BIAS_CELL_TYPE:BIAS_CELL_TYPE_KEY pair is one group.
declare -A BIAS_GROUPS        # "biasName:biasKey" -> space-separated indices
declare -A BIAS_JOB_IDS       # "biasName:biasKey" -> SLURM job ID of 040

for i in $(seq 0 $((N-1))); do
  group_key="${BIAS_NAMES[$i]}:${BIAS_KEYS[$i]}"
  BIAS_GROUPS["${group_key}"]+=" ${i}"
done

echo ""
echo "Bias groups: ${#BIAS_GROUPS[@]}"
for group_key in "${!BIAS_GROUPS[@]}"; do
  indices=(${BIAS_GROUPS["${group_key}"]})
  echo "  ${group_key} -> ${#indices[@]} cell type(s)"
  for idx in "${indices[@]}"; do
    echo "    - ${CT_NAMES[$idx]} (${CT_KEYS[$idx]})"
  done
done

# ── Helper: submit a single SLURM job ──
submit_one() {
  local script=$1
  local dep=$2
  local args=${3:-}

  local sbatch_flags="--export=ALL"
  if [[ -n "${dep}" ]]; then
    sbatch_flags="${sbatch_flags} --dependency=afterok:${dep}"
  fi

  if [[ "${DRY_RUN}" == true ]]; then
    echo "  [DRY-RUN] sbatch ${sbatch_flags} ${script} ${args}" >&2
    echo "DRY_$(date +%s%N)"  # fake job ID for dry-run chaining
  else
    local jid=$(sbatch ${sbatch_flags} ${script} ${args} | awk '{print $4}')
    echo "  Submitted ${script} ${args} -> job ${jid}" >&2
    echo ${jid}
  fi
}

# ==============================================================================
# PHASE 1: Submit bias model for each unique bias group
# ==============================================================================

FROM_STEP=010
if [[ -n "${FROM_FLAG}" ]]; then
  FROM_STEP=$(echo "${FROM_FLAG}" | grep -oP '\d+')
  FROM_STEP=$((10#${FROM_STEP}))
fi

echo ""
echo "=== Phase 1: Bias models ==="

for group_key in "${!BIAS_GROUPS[@]}"; do
  IFS=: read -r bias_ct bias_key <<< "${group_key}"
  BIAS_MODEL_PATH="./results/shared/bias_model_${bias_ct}/models/bias.h5"

  echo ""
  echo "--- Bias group: ${bias_ct} (${bias_key}) ---"

  # Export bias variables so sourced config.sh picks them up
  export BIAS_CELL_TYPE="${bias_ct}"
  export BIAS_CELL_TYPE_KEY="${bias_key}"

  # Also set CELL_TYPE to bias cell type for the --bias steps (010-030),
  # since those scripts override CELL_TYPE internally via the --bias flag,
  # but config.sh needs BIAS_CELL_TYPE to be correct for the override.

  if [[ -f "${BIAS_MODEL_PATH}" ]]; then
    echo "  Bias model already exists: ${BIAS_MODEL_PATH}"
    echo "  Skipping bias training for this group."
    BIAS_JOB_IDS["${group_key}"]=""
  elif [[ ${FROM_STEP} -gt 40 ]]; then
    echo "  --from ${FROM_STEP} skips bias steps. Assuming bias model exists."
    BIAS_JOB_IDS["${group_key}"]=""
  else
    echo "  Submitting bias pipeline (010-030 --bias, then 040)..."

    prev=""

    if [[ ${FROM_STEP} -le 10 ]]; then
      jid=$(submit_one 010_make_fragments.sh "${prev}" "--bias")
      prev=${jid}
    fi

    if [[ ${FROM_STEP} -le 20 ]]; then
      jid=$(submit_one 020_call_peaks.sh "${prev}" "--bias")
      prev=${jid}
    fi

    if [[ ${FROM_STEP} -le 30 ]]; then
      jid=$(submit_one 030_prep_inputs.sh "${prev}" "--bias")
      prev=${jid}
    fi

    if [[ ${FROM_STEP} -le 40 ]]; then
      jid=$(submit_one 040_train_bias_model.sh "${prev}")
      prev=${jid}
    fi

    BIAS_JOB_IDS["${group_key}"]="${prev}"
    echo "  Final bias job: ${prev}"
  fi
done

# ==============================================================================
# PHASE 2: Fan out all cell types, each depending on its bias group's job
# ==============================================================================

echo ""
echo "=== Phase 2: Cell type pipelines ==="

for i in $(seq 0 $((N-1))); do
  ct="${CT_NAMES[$i]}"
  ct_key="${CT_KEYS[$i]}"
  bias_ct="${BIAS_NAMES[$i]}"
  bias_key="${BIAS_KEYS[$i]}"
  group_key="${bias_ct}:${bias_key}"
  bias_job="${BIAS_JOB_IDS["${group_key}"]}"

  echo ""
  echo "--- ${ct} (${ct_key}) ---"

  # Export cell type variables for this run
  export CELL_TYPE="${ct}"
  export CELL_TYPE_KEY="${ct_key}"
  export BIAS_CELL_TYPE="${bias_ct}"
  export BIAS_CELL_TYPE_KEY="${bias_key}"

  # Build run_pipeline.sh arguments
  RUN_ARGS="--skip-bias"
  if [[ -n "${bias_job}" ]]; then
    RUN_ARGS="${RUN_ARGS} --after ${bias_job}"
  fi
  if [[ -n "${FROM_FLAG}" ]]; then
    RUN_ARGS="${RUN_ARGS} ${FROM_FLAG}"
  fi

  echo "  Running: bash run_pipeline.sh ${RUN_ARGS}"

  if [[ "${DRY_RUN}" == true ]]; then
    echo "  [DRY-RUN] Would run: bash run_pipeline.sh ${RUN_ARGS}"
  else
    bash run_pipeline.sh ${RUN_ARGS}
  fi

  # Pause between cell types to avoid hammering the SLURM scheduler
  if [[ $i -lt $((N-1)) ]]; then
    sleep 5
  fi
done

echo ""
echo "=============================================="
echo "All cell types dispatched."
echo "Log file:    ${DISPATCH_LOG}"
echo "Monitor with: squeue -u \$USER"
echo "=============================================="
