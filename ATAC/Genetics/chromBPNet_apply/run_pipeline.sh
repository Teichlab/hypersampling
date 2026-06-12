#!/bin/bash
# ==============================================================================
# run_pipeline.sh — ChromBPNet variant interpretation pipeline
# ==============================================================================
#
# Usage:
#   bash run_pipeline.sh              # full pipeline (SLURM)
#   bash run_pipeline.sh --local      # full pipeline (local)
#   bash run_pipeline.sh --from 020   # resume from attribution
#   bash run_pipeline.sh --from 050   # just re-plot
#
# Dependency graph:
#
#   010 ──→ 015 ──┐
#     ├──→ 020 ──┤
#     │    └→ 025┤
#     ├──→ 040   ↓
#     │         050, 060
#   030 (independent)
#
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
source "${SCRIPT_DIR}/config.sh"
cd "${SCRIPT_DIR}"
mkdir -p logs "${STATE_DIR}"

# ── Parse arguments ──────────────────────────────────────────────────────────

FROM=10
LOCAL=false
while [[ $# -gt 0 ]]; do
    case $1 in
        --from)  FROM=$((10#$(echo "$2" | tr -dc '0-9'))); shift 2 ;;
        --local) LOCAL=true; shift ;;
        *)       echo "Unknown: $1" >&2; exit 1 ;;
    esac
done

# ── Banner ───────────────────────────────────────────────────────────────────

echo "=============================================="
echo "ChromBPNet variant interpretation pipeline"
echo "=============================================="
echo "  Script dir:    ${SCRIPT_DIR}"
echo "  Input CSV:     ${INPUT_CSV}"
echo "  Start from:    $(printf '%03d' ${FROM})"
echo "  Mode:          $(${LOCAL} && echo local || echo SLURM)"
echo "  L1/L2/L3:      ${LEVEL1_PLOT_WINDOW}/${LEVEL2_PLOT_WINDOW}/${LEVEL3_PLOT_WINDOW} bp"
echo "  MAF:           ${MAF_THRESHOLD}"
echo "  P2G FDR:       ${P2G_FDR}"
echo "=============================================="

# ── Helpers ──────────────────────────────────────────────────────────────────

run_local() {
    local step="$1"; shift
    echo -e "\n── ${step} ──"
    conda run -n "${CONDA_ENV}" python "$@" 2>&1 | tee "logs/${step}.log"
}

# submit NAME PARTITION ACCOUNT TIME CPUS [--gpu] [--dep ID[:ID]] -- CMD...
#   Prints the numeric job ID to stdout.  Progress goes to stderr.
submit() {
    local name="$1" partition="$2" account="$3" tlimit="$4" cpus="$5"
    shift 5

    local gpu="" dep=""
    while [[ $# -gt 0 && "$1" != "--" ]]; do
        case $1 in
            --gpu) gpu="--gres=gpu:1"; shift ;;
            --dep) dep="--dependency=afterok:$2"; shift 2 ;;
            *)     echo "submit(): unknown flag $1" >&2; exit 1 ;;
        esac
    done
    [[ "${1:-}" == "--" ]] && shift

    local wrap="set -euo pipefail"
    wrap+=" && source '${SCRIPT_DIR}/config.sh'"
    wrap+=" && eval \"\$(conda shell.bash hook)\" && conda activate '${CONDA_ENV}'"
    [[ -n "${gpu}" ]] && wrap+=" && export LD_LIBRARY_PATH=\${CONDA_PREFIX}/lib:\${LD_LIBRARY_PATH:-}"
    wrap+=" && cd '${SCRIPT_DIR}' && $*"

    local jid
    jid=$(sbatch --parsable \
        -J "${name}" \
        -p "${partition}" -A "${account}" \
        -N 1 -n 1 -c "${cpus}" \
        -t "${tlimit}" \
        -o "${SCRIPT_DIR}/logs/%x-%j.out" -e "${SCRIPT_DIR}/logs/%x-%j.err" \
        --mail-type=ALL --mail-user="${SLURM_MAIL}" \
        ${gpu} ${dep} \
        --wrap "${wrap}")

    echo "  ${name} → ${jid}${dep:+  (${dep})}" >&2
    echo "${jid}"
}

# Join non-empty job IDs with colons for afterok dependency chains.
dep_list() {
    local out=""
    for jid in "$@"; do
        [[ -n "${jid}" ]] && out="${out:+${out}:}${jid}"
    done
    echo "${out}"
}

# ── Job IDs ──────────────────────────────────────────────────────────────────

J010="" J015="" J020="" J025="" J030="" J040="" J050="" J060=""

# ── 010  Score variants (GPU) ────────────────────────────────────────────────

if (( FROM <= 10 )); then
    echo -e "\n── 010: Score variants ──"
    if ${LOCAL}; then
        run_local 010 010_score_variants.py
    else
        J010=$(submit 010_score \
            "${SLURM_PARTITION_GPU}" "${SLURM_ACCOUNT_GPU}" \
            "${SLURM_TIME_010}" 4 \
            --gpu \
            -- python 010_score_variants.py)
    fi
fi

# ── 015  Common variants + LD (GPU, after 010) ──────────────────────────────

if (( FROM <= 15 )); then
    echo -e "\n── 015: Score common variants + LD ──"
    if ${LOCAL}; then
        run_local 015 015_score_region.py
    else
        J015=$(submit 015_region \
            "${SLURM_PARTITION_GPU}" "${SLURM_ACCOUNT_GPU}" \
            "${SLURM_TIME_015}" 4 \
            --gpu ${J010:+--dep "${J010}"} \
            -- python 015_score_region.py)
    fi
fi

# ── 020  Attribution (GPU, after 010) ────────────────────────────────────────

if (( FROM <= 20 )); then
    echo -e "\n── 020: Attribution ──"
    if ${LOCAL}; then
        run_local 020 020_attribution.py
    else
        J020=$(submit 020_attrib \
            "${SLURM_PARTITION_GPU}" "${SLURM_ACCOUNT_GPU}" \
            "${SLURM_TIME_020}" 4 \
            --gpu ${J010:+--dep "${J010}"} \
            -- python 020_attribution.py)
    fi
fi

# ── 025  Motif matching (CPU, after 020) ─────────────────────────────────────

if (( FROM <= 25 )); then
    echo -e "\n── 025: Motif matching ──"
    if ${LOCAL}; then
        run_local 025 025_motif_match.py
    else
        J025=$(submit 025_motif \
            "${SLURM_PARTITION_CPU}" "${SLURM_ACCOUNT_CPU}" \
            "${SLURM_TIME_025}" 4 \
            ${J020:+--dep "${J020}"} \
            -- python 025_motif_match.py)
    fi
fi

# ── 030  Genotype boxplots (CPU, independent) ────────────────────────────────

if (( FROM <= 30 )); then
    echo -e "\n── 030: Genotype boxplots ──"
    if ${LOCAL}; then
        run_local 030 030_genotype_boxplots.py
    else
        J030=$(submit 030_boxplots \
            "${SLURM_PARTITION_CPU}" "${SLURM_ACCOUNT_CPU}" \
            "${SLURM_TIME_030}" 4 \
            -- python 030_genotype_boxplots.py)
    fi
fi

# ── 040  ASA scatter (CPU, after 010) ────────────────────────────────────────

if (( FROM <= 40 )); then
    echo -e "\n── 040: ASA vs predicted scatter ──"
    if ${LOCAL}; then
        run_local 040 040_asa_scatter.py --csv "${INPUT_CSV}"
    else
        J040=$(submit 040_scatter \
            "${SLURM_PARTITION_CPU}" "${SLURM_ACCOUNT_CPU}" \
            "${SLURM_TIME_040}" 1 \
            ${J010:+--dep "${J010}"} \
            -- python 040_asa_scatter.py --csv "${INPUT_CSV}")
    fi
fi

# ── 050  Locus plots (CPU, after 015 + 020 + 025) ───────────────────────────

if (( FROM <= 50 )); then
    echo -e "\n── 050: Locus plots ──"
    if ${LOCAL}; then
        run_local 050 050_locus_plots.py --workers 12
    else
        DEPS=$(dep_list "${J015}" "${J020}" "${J025}")
        J050=$(submit 050_locus \
            "${SLURM_PARTITION_CPU}" "${SLURM_ACCOUNT_CPU}" \
            "${SLURM_TIME_050}" 12 \
            ${DEPS:+--dep "${DEPS}"} \
            -- python 050_locus_plots.py --workers 12)
    fi
fi

# ── 060  GWAS locus plots (CPU, after 015 + 020 + 025) ──────────────────────

if (( FROM <= 60 )); then
    echo -e "\n── 060: GWAS locus plots ──"
    if ${LOCAL}; then
        run_local 060 060_locus_plot_gwas.py
    else
        DEPS=$(dep_list "${J015}" "${J020}" "${J025}")
        J060=$(submit 060_gwas_locus \
            "${SLURM_PARTITION_CPU}" "${SLURM_ACCOUNT_CPU}" \
            "${SLURM_TIME_050}" 12 \
            ${DEPS:+--dep "${DEPS}"} \
            -- python 060_locus_plot_gwas.py)
    fi
fi

# ── Summary ──────────────────────────────────────────────────────────────────

echo ""
echo "=============================================="
if ${LOCAL}; then
    echo "Pipeline complete."
else
    echo "Submitted jobs:"
    for pair in 010:"${J010}" 015:"${J015}" 020:"${J020}" 025:"${J025}" \
                030:"${J030}" 040:"${J040}" 050:"${J050}" 060:"${J060}"; do
        step="${pair%%:*}"
        jid="${pair#*:}"
        [[ -n "${jid}" ]] && printf "  %-6s %s\n" "${step}" "${jid}"
    done
    echo ""
    echo "Monitor:  squeue -u \$USER"
    echo "Cancel:   scancel <jobid>"
fi
echo "=============================================="
