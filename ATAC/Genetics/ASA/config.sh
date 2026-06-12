#!/bin/bash
# =============================================================================
# scGenetics — Configuration
# =============================================================================

# --- Analysis levels ---
export ANALYSIS_LEVELS=""

# --- Input: large files (absolute paths) ---
export EXPRESSION_PATH="/path/to/data/projects/hypersampling/data/GEX/objects/hypersampling_cell_state_annotated_12Nov2024___global_with_latent_variables___main.h5ad"
export EXPRESSION_KEY=""
export PEAKS_PATH="/path/to/data/projects/hypersampling/data/mudata/global_with_scVI.h5mu"
export PEAKS_KEY="atac"

# --- Input: reference genome (absolute paths) ---
export REF_FASTA="/path/to/refdata/software/cellranger/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa"
export GTF_PATH="/path/to/refdata/software/cellranger/refdata-gex-GRCh38-2020-A/genes/genes.gtf"
export STAR_INDEX="./data/star_index_2710b"

# --- Input: WASP + tools (absolute paths) ---
export WASP_SCRIPTS="/path/to/data/software/WASP/mapping"
export CONDA_ENV="scGenetics"

# --- Genotyping parameters ---
export GENOTYPE_MIN_READS=30
export GENOTYPE_HOM_REF_THRESH=0.20
export GENOTYPE_HOM_ALT_THRESH=0.80

# --- ASE/ASA parameters ---
export ASE_FDR_THRESH=0.15 # just for display purposes, not during testing
export ASE_MIN_READS=10
export ASE_MIN_DONOR=4
export ASE_MIN_AGREE_FRAC=0.70

# --- QTL parameters ---
export QTL_FDR_THRESH=0.10
export QTL_MIN_DONORS=5
export QTL_MIN_GENOTYPES=3
export QTL_MIN_DONORS_PER_GENOTYPE=3
export QTL_MIN_CELLS_PER_DATUM=10
export QTL_MIN_MEAN_GENE_COUNT=1
export QTL_MIN_MEAN_FRAG_COUNT=1
export QTL_PROXIMITY_WINDOW=2000

# --- Compute ---
export N_WORKERS=36

# --- SLURM: Stage 1 ---
export STAGE1_PARTITION="icelake-himem"
export STAGE1_ACCOUNT="YOUR_CPU_ACCOUNT"
export STAGE1_CORES=36
export STAGE1_TIME="2:00:00"

# --- SLURM: WASP jobs ---
export WASP_PARTITION="icelake-himem"
export WASP_ACCOUNT="YOUR_CPU_ACCOUNT"
export WASP_GEX_CORES=6
export WASP_ATAC_CORES=2
export WASP_TIME="1:00:00"

# --- SLURM: Stage 2 ---
export STAGE2_PARTITION="icelake-himem"
export STAGE2_ACCOUNT="YOUR_CPU_ACCOUNT"
export STAGE2_CORES=36
export STAGE2_TIME="12:00:00"

# --- SLURM: notifications ---
export SLURM_EMAIL="your-email@example.com"
