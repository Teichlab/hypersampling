#!/bin/bash
#SBATCH -J 020_call_peaks
#SBATCH -p icelake-himem
#SBATCH -A YOUR_CPU_ACCOUNT
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 12
#SBATCH -t 6:00:00
#SBATCH -e logs/%x-%j.err
#SBATCH -o logs/%x-%j.out
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your-email@example.com

# ==============================================================================
# 020_call_peaks.sh — Call peaks on pseudobulk fragments with MACS2
# ==============================================================================
# By default uses CELL_TYPE from config.sh.
# To call peaks for the bias cell type:
#   sbatch 020_call_peaks.sh --bias

set -euo pipefail
source config.sh

if [[ "${1:-}" == "--bias" ]]; then
  CELL_TYPE="${BIAS_CELL_TYPE}"
  CELL_TYPE_KEY="${BIAS_CELL_TYPE_KEY}"
  BASE_DIR="./results/${CELL_TYPE_KEY}/${CELL_TYPE}"
  FRAG_FILE="${BASE_DIR}/${CELL_TYPE}__sorted.tsv"
  PEAKS_DIR="${BASE_DIR}/peaks"
  FORMATTED_PEAKS="${PEAKS_DIR}/${CELL_TYPE}__peaks_formatted.narrowPeak"
fi

mkdir -p logs ${PEAKS_DIR}

eval "$(conda shell.bash hook)"
conda activate ${CONDA_ENV}

job_header
echo "Input:  ${FRAG_FILE}"
echo "Output: ${FORMATTED_PEAKS}"

if [[ -f "${FORMATTED_PEAKS}" ]]; then
  n=$(wc -l < ${FORMATTED_PEAKS})
  echo "Formatted peaks already exist: ${FORMATTED_PEAKS} (${n} peaks). Skipping."
  job_footer
  exit 0
fi

macs2 callpeak \
  -t ${FRAG_FILE} \
  -f BED \
  -n ${CELL_TYPE} \
  -g hs \
  --outdir ${PEAKS_DIR} \
  -p 0.01 \
  --shift -75 \
  --extsize 150 \
  --nomodel \
  -B --SPMR \
  --keep-dup all \
  --call-summits

n_raw=$(wc -l < ${PEAKS_DIR}/${CELL_TYPE}_peaks.narrowPeak)
echo "Raw peaks: ${n_raw}"

# Sort by signal (col 8) to a temp file, then take top 300k and re-sort by
# position.  This avoids sort|head in a single pipeline, which triggers
# SIGPIPE (exit 13) under set -o pipefail.
TMPFILE="${PEAKS_DIR}/${CELL_TYPE}__peaks_sorted_by_signal.narrowPeak"

sort -k 8gr,8gr ${PEAKS_DIR}/${CELL_TYPE}_peaks.narrowPeak \
  > ${TMPFILE}

head -n 300000 ${TMPFILE} \
  | sort -k 1,1 -k2,2n \
  > ${PEAKS_DIR}/${CELL_TYPE}__peaks_top.narrowPeak

rm -f ${TMPFILE}

bedtools intersect -v \
  -a ${PEAKS_DIR}/${CELL_TYPE}__peaks_top.narrowPeak \
  -b ${BLACKLIST} \
  > ${PEAKS_DIR}/${CELL_TYPE}__peaks_filtered.narrowPeak

n_filt=$(wc -l < ${PEAKS_DIR}/${CELL_TYPE}__peaks_filtered.narrowPeak)
echo "Filtered peaks (no blacklist): ${n_filt}"

python3 -c "
with open('${PEAKS_DIR}/${CELL_TYPE}__peaks_filtered.narrowPeak') as f_in, \
     open('${FORMATTED_PEAKS}', 'w') as f_out:
    for line in f_in:
        cols = line.strip().split('\t')
        chrom, start, summit_offset = cols[0], int(cols[1]), int(cols[9])
        midpoint = start + summit_offset
        f_out.write(f'{chrom}\t{midpoint - 500}\t{midpoint + 500}\t.\t.\t.\t.\t.\t.\t500\n')
"

n_final=$(wc -l < ${FORMATTED_PEAKS})
echo "Formatted peaks for ChromBPNet: ${n_final}"

job_footer
