#!/bin/bash

# ============================================================================
# 02_mkref.sh — Build CellRanger custom reference
#
# Concatenates the transgene contig (from 01_extract_transgenes.py) with the
# standard GRCh38-2024-A reference, then runs cellranger mkref.
#
# Prerequisites:
# - Run 01_extract_transgenes.py first to generate transgene.fa and transgene.gtf
# - snapgene_reader: pip install snapgene_reader
#
# Usage:
# cd jorgensen/custom_genome
# bash 02_mkref.sh          # prepares files + submits SLURM job
#
# Note: Uses ampere (GPU) partition because cellranger/9.0.1 has a GLIBC_2.34
# incompatibility on cclake nodes as of April 2026.
# ============================================================================

set -euo pipefail

BASEDIR=/path/to/data/heart_team_data/jorgensen
CUSTOM_GENOME=${BASEDIR}/custom_genome
ORIG_REF=/path/to/refdata/software/cellranger/refdata-gex-GRCh38-2024-A

# ── 1. Check prerequisites ───────────────────────────────────────────────────

if [ ! -f "${CUSTOM_GENOME}/transgene.fa" ] || [ ! -f "${CUSTOM_GENOME}/transgene.gtf" ]; then
    echo "ERROR: transgene.fa and/or transgene.gtf not found."
    echo "Run 01_extract_transgenes.py first."
    exit 1
fi

echo "Using transgene files:"
echo "  $(wc -c < "${CUSTOM_GENOME}/transgene.fa") bytes - transgene.fa"
echo "  $(wc -l < "${CUSTOM_GENOME}/transgene.gtf") lines - transgene.gtf"

# ── 2. Build combined FASTA and GTF ──────────────────────────────────────────

echo ""
echo "Combining reference genome with transgene..."

# Concatenate FASTA
cat "${ORIG_REF}/fasta/genome.fa" "${CUSTOM_GENOME}/transgene.fa" > "${CUSTOM_GENOME}/genome_plus_transgene.fa"
echo "  Combined FASTA created: $(wc -c < "${CUSTOM_GENOME}/genome_plus_transgene.fa") bytes"

# Concatenate GTF (decompress original first)
if [ -f "${ORIG_REF}/genes/genes.gtf.gz" ]; then
    zcat "${ORIG_REF}/genes/genes.gtf.gz" > "${CUSTOM_GENOME}/genes_original.gtf"
elif [ -f "${ORIG_REF}/genes/genes.gtf" ]; then
    cp "${ORIG_REF}/genes/genes.gtf" "${CUSTOM_GENOME}/genes_original.gtf"
else
    echo "ERROR: Cannot find genes.gtf or genes.gtf.gz in ${ORIG_REF}/genes/"
    exit 1
fi

cat "${CUSTOM_GENOME}/genes_original.gtf" "${CUSTOM_GENOME}/transgene.gtf" > "${CUSTOM_GENOME}/genes_plus_transgene.gtf"
echo "  Combined GTF created: $(wc -l < "${CUSTOM_GENOME}/genes_plus_transgene.gtf") lines"

# ── 3. Submit cellranger mkref ───────────────────────────────────────────────

mkdir -p "${BASEDIR}/logs/mkref"

MKREF_SCRIPT=${CUSTOM_GENOME}/slurm_mkref.sh

cat > "${MKREF_SCRIPT}" <<'SLURM_EOF'
#!/bin/bash
#SBATCH -p ampere
#SBATCH -A YOUR_GPU_ACCOUNT
#SBATCH -N 1
#SBATCH -n 1
#SBATCH --gres=gpu:1
#SBATCH -t 01:00:00
#SBATCH -J cr_mkref
#SBATCH -e ./logs/mkref/mkref.%j.e
#SBATCH -o ./logs/mkref/mkref.%j.o
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your-email@example.com

BASEDIR=/path/to/data/heart_team_data/jorgensen
cd "${BASEDIR}/custom_genome"

module load cellranger/9.0.1

cellranger mkref \
    --genome=GRCh38_plus_transgenes \
    --fasta="${BASEDIR}/custom_genome/genome_plus_transgene.fa" \
    --genes="${BASEDIR}/custom_genome/genes_plus_transgene.gtf" \
    --nthreads="${SLURM_CPUS_PER_TASK:-16}"

echo ""
echo "Custom reference build complete"
ls -la "${BASEDIR}/custom_genome/GRCh38_plus_transgenes/"
SLURM_EOF

echo ""
echo "Next step: sbatch slurm_mkref.sh"
echo ""
echo "Once complete, run: bash custom_genome/03_run_multi.sh"