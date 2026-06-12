#!/bin/bash
# =============================================================================
# scGenetics — pipeline launcher
#
# Usage:
#   bash run_pipeline.sh                 # run the full pipeline on SLURM
#   bash run_pipeline.sh local           # run stage 1 interactively
#   bash run_pipeline.sh --from 100      # resume pipeline starting at step 100
#   bash run_pipeline.sh local --from 030  # resume stage 1 locally at step 030
#
# Step IDs are the 3-digit prefix of the pipeline scripts (010, 020, …, 120).
# Starting at a stage 1 step (010–040) still auto-chains WASP and stage 2.
# Starting at a stage 2 step (050–120) submits stage 2 directly.
# =============================================================================
set -eo pipefail
source config.sh
mkdir -p ./logs

# ─── Step registry (keep in sync with run_stage1.sh / run_stage2.sh) ─────────
# Format: "STEP_ID STAGE SCRIPT"
STEPS=(
    "010 1 010_genotype.py"
    "020 1 020_genotype_validation.py"
    "030 1 030_bam_qc.py"
    "040 1 040_wasp_setup.py"
    "050 2 050_postwasp_qc.py"
    "060 2 060_allele_count.py"
    "070 2 070_pseudobulk.py"
    "080 2 080_ase.py"
    "090 2 090_caqtl.py"
    "100 2 100_eqtl.py"
    "110 2 report_AS.py"
    "120 2 report_QTL.py"
)

# ─── Parse args ──────────────────────────────────────────────────────────────
MODE="slurm"
FROM_STEP=""
while [ $# -gt 0 ]; do
    case "$1" in
        local)     MODE="local"; shift ;;
        --from)    FROM_STEP="$2"; shift 2 ;;
        --from=*)  FROM_STEP="${1#--from=}"; shift ;;
        -h|--help)
            sed -n '2,13p' "$0"; exit 0 ;;
        *) echo "Unknown arg: $1" >&2; exit 1 ;;
    esac
done

# Validate FROM_STEP if provided
if [ -n "$FROM_STEP" ]; then
    found=0
    for entry in "${STEPS[@]}"; do
        if [ "$(echo "$entry" | awk '{print $1}')" = "$FROM_STEP" ]; then
            found=1; break
        fi
    done
    if [ $found -eq 0 ]; then
        echo "Error: --from $FROM_STEP is not a known step." >&2
        echo "Valid steps: $(for e in "${STEPS[@]}"; do echo -n "$(echo "$e" | awk '{print $1}') "; done)" >&2
        exit 1
    fi
fi

# Determine which stage the starting step belongs to (default = stage 1)
START_STAGE=1
if [ -n "$FROM_STEP" ]; then
    for entry in "${STEPS[@]}"; do
        id=$(echo "$entry" | awk '{print $1}')
        stg=$(echo "$entry" | awk '{print $2}')
        if [ "$id" = "$FROM_STEP" ]; then
            START_STAGE=$stg; break
        fi
    done
fi

# ─── Local mode (stage 1 only, as before) ────────────────────────────────────
if [ "$MODE" = "local" ]; then
    if [ "$START_STAGE" -eq 2 ]; then
        echo "Error: local mode only supports stage 1 steps (010–040)." >&2
        echo "For stage 2 steps use SLURM: bash run_pipeline.sh --from $FROM_STEP" >&2
        exit 1
    fi
    eval "$(conda shell.bash hook)"
    conda activate "${CONDA_ENV}"
    started=0
    for entry in "${STEPS[@]}"; do
        id=$(echo "$entry" | awk '{print $1}')
        stg=$(echo "$entry" | awk '{print $2}')
        scr=$(echo "$entry" | awk '{print $3}')
        [ "$stg" = "1" ] || continue
        if [ -z "$FROM_STEP" ] || [ "$id" = "$FROM_STEP" ] || [ "$started" = "1" ]; then
            started=1
            echo ">>> $scr"
            python -u "$scr"
        fi
    done
    echo "Stage 1 complete. Submit WASP, then: sbatch run_stage2.sh"
    exit 0
fi

# ─── SLURM mode ──────────────────────────────────────────────────────────────
if [ "$START_STAGE" -eq 1 ]; then
    # Stage 1 → stage 1 SLURM job, which still chains WASP + stage 2
    jobid=$(sbatch --parsable \
        --export=ALL,FROM_STEP="${FROM_STEP}" \
        -p "${STAGE1_PARTITION}" -A "${STAGE1_ACCOUNT}" -c "${STAGE1_CORES}" \
        -t "${STAGE1_TIME}" --mail-user="${SLURM_EMAIL}" \
        run_stage1.sh)
    if [ -n "$FROM_STEP" ]; then
        echo "Submitted stage 1 from step ${FROM_STEP} (job ${jobid}). Stage 2 auto-chained after WASP."
    else
        echo "Submitted stage 1 (job ${jobid}). Stage 2 auto-chained after WASP."
    fi
else
    # Stage 2 → submit stage 2 directly, no WASP chaining
    jobid=$(sbatch --parsable \
        --export=ALL,FROM_STEP="${FROM_STEP}" \
        -p "${STAGE2_PARTITION}" -A "${STAGE2_ACCOUNT}" -c "${STAGE2_CORES}" \
        -t "${STAGE2_TIME}" --mail-user="${SLURM_EMAIL}" \
        run_stage2.sh)
    echo "Submitted stage 2 from step ${FROM_STEP} (job ${jobid})."
fi
