#!/bin/bash
# ==============================================================================
# ChromBPNet configuration
# ==============================================================================
# All four cell-type variables can be overridden via environment variables,
# enabling parallel dispatch of multiple cell types from dispatch_multi.sh.

# Cell type to train ChromBPNet on
CELL_TYPE="${CELL_TYPE:-MyeloidCells}"
CELL_TYPE_KEY="${CELL_TYPE_KEY:-cell_type_12Nov2024}"

# Cell type used for bias model (deepest available cell type)
BIAS_CELL_TYPE="${BIAS_CELL_TYPE:-VentricularCardiomyocytes}"
BIAS_CELL_TYPE_KEY="${BIAS_CELL_TYPE_KEY:-cell_type_12Nov2024}"

# Fragment caps (subsample if more than this many fragments)
# ChromBPNet paper shows stable performance down to 25M reads
BIAS_FRAG_CAP=50000000    # 50M — more than enough for Tn5 bias
MODEL_FRAG_CAP=50000000   # 50M — stable motif discovery per paper benchmarks

# Peak cap for contribution scores (step 060)
# Keeps top peaks by -log10(pvalue); motif discovery saturates well below 150k
MAX_PEAKS=150000

# ArchR project
ARCHR_PROJECT="/path/to/data/projects/hypersampling/data/ATAC/hypersampling_project"

# Reference genome
REF_FASTA="/path/to/refdata/software/cellranger/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa"

# Chromosome sizes (hg38)
CHROMSIZES="./data/hg38.chrom.sizes"

# ENCODE blacklist
BLACKLIST="./data/hg38-blacklist.v2.bed"

# JASPAR motif database (for modisco report / TOMTOM matching)
JASPAR_MEME="./data/motif_db.meme"

# Derived paths — cell type (don't edit below this line)
BASE_DIR="./results/${CELL_TYPE_KEY}/${CELL_TYPE}"
FRAG_FILE="${BASE_DIR}/${CELL_TYPE}__sorted.tsv"
PEAKS_DIR="${BASE_DIR}/peaks"
FORMATTED_PEAKS="${PEAKS_DIR}/${CELL_TYPE}__peaks_formatted.narrowPeak"
SPLITS_DIR="${BASE_DIR}/splits"
NEGATIVES_DIR="${BASE_DIR}/negatives"
MODELS_DIR="${BASE_DIR}/models"
CONTRIBS_DIR="${BASE_DIR}/contribs"
MODISCO_DIR="${BASE_DIR}/modisco"

# Derived paths — bias model (shared across cell types)
BIAS_DIR="./results/shared/bias_model_${BIAS_CELL_TYPE}"
BIAS_BASE="./results/${BIAS_CELL_TYPE_KEY}/${BIAS_CELL_TYPE}"

# Conda environment names
CONDA_ENV="chrombpnet"
CONDA_ENV_ARCHR="ArchR"

# ── Local scratch for temporary files ──
# CSD3 /local/ is node-local SSD (~876GB). Using it for TMPDIR keeps sort,
# MACS2, and other tools off the shared Lustre filesystem.
if [[ -n "${SLURM_JOB_ID:-}" ]]; then
  export TMPDIR="/local/tmp/${SLURM_JOB_ID}"
  mkdir -p "$TMPDIR"
  trap "rm -rf $TMPDIR" EXIT
fi

# ── Helper: subsample fragments if needed ──
# Returns ONLY the file path to stdout. All status messages go to stderr.
subsample_fragments() {
  local frag_file=$1
  local cap=$2
  local label=$3

  local n_frags=$(wc -l < ${frag_file})
  echo "${label}: ${n_frags} fragments, cap: ${cap}" >&2

  if [[ ${n_frags} -gt ${cap} ]]; then
    local subsampled="${frag_file%.tsv}__subsampled.tsv"
    echo "Subsampling to ${cap} fragments..." >&2
    shuf -n ${cap} ${frag_file} | LC_ALL=C sort -k1,1 -k2,2n > ${subsampled}
    echo "Subsampled file: ${subsampled}" >&2
    echo ${subsampled}
  else
    echo "No subsampling needed." >&2
    echo ${frag_file}
  fi
}

# ── Helper: timing and node info ──
job_header() {
  echo "=============================================="
  echo "Job:        ${SLURM_JOB_NAME:-unknown}"
  echo "Job ID:     ${SLURM_JOB_ID:-unknown}"
  echo "Submit:     ${SLURM_SUBMIT_HOST:-unknown}"
  echo "Node:       $(hostname)"
  echo "Cell type:  ${CELL_TYPE}"
  echo "Key:        ${CELL_TYPE_KEY}"
  echo "Started:    $(date)"
  echo "=============================================="
  START_TIME=$(date +%s)
}

job_footer() {
  local end_time=$(date +%s)
  local duration=$((end_time - START_TIME))
  echo "=============================================="
  echo "Completed:  $(date)"
  echo "Duration:   $(printf '%02d:%02d:%02d' $((duration/3600)) $((duration%3600/60)) $((duration%60)))"
  echo "=============================================="
}
