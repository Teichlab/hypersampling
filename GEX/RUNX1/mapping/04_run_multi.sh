#!/bin/bash

# ============================================================================
# 03_run_multi.sh — Run CellRanger multi with custom reference
#
# Creates multi config CSVs and submits SLURM jobs for both GEM wells
# (SITTA5 and SITTB9) using the custom GRCh38 + transgene reference.
#
# Key changes from original run:
# - Custom reference: GRCh38 + RUNX1_OE_transgene contig (4179 bp)
# - include-introns=false (removes pre-mRNA/nascent transcript signal)
# - create-bam=true (for downstream pileup inspection)
# - Output dirs: SITTA5_ocm_v2 / SITTB9_ocm_v2 (originals preserved)
#
# Prerequisites:
# - 02_mkref.sh must have completed successfully
# - GRCh38_plus_transgenes/ directory must exist in custom_genome/
#
# Usage:
# cd jorgensen/custom_genome
# bash 03_run_multi.sh
# ============================================================================

set -euo pipefail

BASEDIR=/path/to/data/heart_team_data/jorgensen
CUSTOM_GENOME=${BASEDIR}/custom_genome
CUSTOM_REF=${CUSTOM_GENOME}/GRCh38_plus_transgenes

# ── 1. Check prerequisites ───────────────────────────────────────────────────

if [ ! -d "${CUSTOM_REF}" ]; then
    echo "ERROR: Custom reference not found at ${CUSTOM_REF}"
    echo "Run 02_mkref.sh first and wait for it to complete."
    exit 1
fi

if [ ! -f "${CUSTOM_REF}/fasta/genome.fa" ]; then
    echo "ERROR: ${CUSTOM_REF}/fasta/genome.fa not found."
    echo "mkref may not have completed successfully. Check logs in logs/mkref/"
    exit 1
fi

echo "Custom reference found: ${CUSTOM_REF}"
echo "  $(ls "${CUSTOM_REF}/" | tr '\n' ' ')"

# ── 2. Create multi config CSVs ──────────────────────────────────────────────

# GEM well 1: SITTA5 (NTC=OB1, Si=OB2, Vector=OB3, OE=OB4)

cat > "${BASEDIR}/multi_SITTA5_v2.csv" <<EOF
[gene-expression]
reference,${CUSTOM_REF}
create-bam,true
include-introns,false

[libraries]
fastq_id,fastqs,feature_types
SITTA5,${BASEDIR}/fastqs_renamed,Gene Expression

[samples]
sample_id,ocm_barcode_ids,description
NTC_SITTA5,OB1,Non-targeting control
Si_SITTA5,OB2,siRNA knockdown
Vector_SITTA5,OB3,Empty vector control
OE_SITTA5,OB4,RUNX1 overexpression
EOF
echo "Created multi_SITTA5_v2.csv"

# GEM well 2: SITTB9 (NTC=OB1, Si=OB2, EMP=OB3, OE=OB4)

cat > "${BASEDIR}/multi_SITTB9_v2.csv" <<EOF
[gene-expression]
reference,${CUSTOM_REF}
create-bam,true
include-introns,false

[libraries]
fastq_id,fastqs,feature_types
SITTB9,${BASEDIR}/fastqs_renamed,Gene Expression

[samples]
sample_id,ocm_barcode_ids,description
NTC_SITTB9,OB1,Non-targeting control
Si_SITTB9,OB2,siRNA knockdown
EMP_SITTB9,OB3,Empty vector control
OE_SITTB9,OB4,RUNX1 overexpression
EOF
echo "Created multi_SITTB9_v2.csv"

# ── 3. Create and submit SLURM jobs ──────────────────────────────────────────

mkdir -p "${BASEDIR}/logs/cellranger_v2"

# SITTA5
cat > "${CUSTOM_GENOME}/slurm_SITTA5_v2.sh" <<'SLURM_EOF'
#!/bin/bash
#SBATCH -p icelake-himem
#SBATCH -A YOUR_CPU_ACCOUNT
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 10
#SBATCH -t 12:00:00
#SBATCH -J cr_A5_v2
#SBATCH -e ./logs/cellranger_v2/SITTA5.%j.e
#SBATCH -o ./logs/cellranger_v2/SITTA5.%j.o
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your-email@example.com

BASEDIR=/path/to/data/heart_team_data/jorgensen
cd "${BASEDIR}"

echo "Submission node: $SLURM_SUBMIT_HOST"

. /etc/profile.d/modules.sh                # Leave this line (enables the module command)
module purge                               # Removes all modules still loaded
module load rhel8/default-icl              # REQUIRED - loads the basic environment

module load cellranger/9.0.1

cellranger multi \
    --id=SITTA5_ocm_v2 \
    --csv="${BASEDIR}/multi_SITTA5_v2.csv" \
    --localcores="${SLURM_CPUS_PER_TASK}" \
    --localmem=200
SLURM_EOF

# SITTB9
cat > "${CUSTOM_GENOME}/slurm_SITTB9_v2.sh" <<'SLURM_EOF'
#!/bin/bash
#SBATCH -p icelake-himem
#SBATCH -A YOUR_CPU_ACCOUNT
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 10
#SBATCH -t 12:00:00
#SBATCH -J cr_B9_v2
#SBATCH -e ./logs/cellranger_v2/SITTB9.%j.e
#SBATCH -o ./logs/cellranger_v2/SITTB9.%j.o
#SBATCH --mail-type=ALL
#SBATCH --mail-user=your-email@example.com

BASEDIR=/path/to/data/heart_team_data/jorgensen
cd "${BASEDIR}"

echo "Submission node: $SLURM_SUBMIT_HOST"

. /etc/profile.d/modules.sh                # Leave this line (enables the module command)
module purge                               # Removes all modules still loaded
module load rhel8/default-icl              # REQUIRED - loads the basic environment

module load cellranger/9.0.1

cellranger multi \
    --id=SITTB9_ocm_v2 \
    --csv="${BASEDIR}/multi_SITTB9_v2.csv" \
    --localcores="${SLURM_CPUS_PER_TASK}" \
    --localmem=200
SLURM_EOF

echo ""
echo "Submitting cellranger multi jobs..."
cd "${BASEDIR}"
A5_JOB=$(sbatch --parsable "${CUSTOM_GENOME}/slurm_SITTA5_v2.sh")
B9_JOB=$(sbatch --parsable "${CUSTOM_GENOME}/slurm_SITTB9_v2.sh")

echo ""
echo "========================================================================"
echo "  Jobs submitted!"
echo "    SITTA5: job ${A5_JOB} -> output dir SITTA5_ocm_v2/"
echo "    SITTB9: job ${B9_JOB} -> output dir SITTB9_ocm_v2/"
echo ""
echo "  Monitor: squeue -u user"
echo "  Logs:    logs/cellranger_v2/"
echo ""
echo "  After completion, re-run SoupOrCell + CellBender on the v2 outputs."
echo "========================================================================"