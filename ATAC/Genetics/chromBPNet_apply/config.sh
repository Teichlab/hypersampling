#!/bin/bash
# ==============================================================================
# config.sh — ChromBPNet variant interpretation pipeline
# ==============================================================================
# All paths and parameters in one place. Source this before running anything.
# The pipeline can be run from any directory — paths here must be absolute.

# ── Reference data ──
PIPELINE_RESULTS="/path/to/data/projects/hypersampling/code/ATAC/chrombpnet/results"
REF_FASTA="./data/genome/genome.fa"
CHROMSIZES="/path/to/data/projects/hypersampling/code/ATAC/chromBPnet/data/hg38.chrom.sizes"
GTF_FILE="/path/to/refdata/software/cellranger/refdata-gex-GRCh38-2020-A/genes/genes.gtf"

# ── BigWigs (ATAC tracks) ──
BIGWIG_DIR="/path/to/data/projects/hypersampling/data/ATAC/hypersampling_project/GroupBigWigs"
BIGWIG_SUFFIX="-TileSize-5-normMethod-ReadsInTSS-ArchR.bw"

# ── scGenetics pipeline (allele-specific pileups + genotype matrix) ──
SCGENETICS_DIR="/path/to/data/projects/hypersampling/code/ATAC/scGenetics_v3"

# ── Peak-to-gene links (ArchR P2G) ──
P2G_DIR="/path/to/data/projects/hypersampling/data/ATAC/p2g"

# ── Gene expression h5ad ──
GEX_H5AD="/path/to/data/projects/hypersampling/data/GEX/objects/hypersampling_cell_state_annotated_12Nov2024___global_with_latent_variables___main.h5ad"

# ── gnomAD v4.1 VCF (per-chromosome, tabix-indexed) ──
GNOMAD_VCF_DIR="/path/to/data/gnomad"

# ── 1000 Genomes Phase 3 (for LD computation) ──
# Download once with: bash setup_1kg.sh
# Expects per-chromosome VCFs: ALL.chr1.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz
KG_VCF_DIR="/path/to/data/1kg_grch38"
KG_POPULATION="EUR"   # LD population (EUR, EAS, AFR, AMR, SAS, or ALL)

# ── Motif database for TOMTOM ──
MOTIF_DB_MEME="/path/to/data/is606/projects/thygenereg/data/analysis/crested/lvl4_merged_UCam/motif_db/motif_db.meme"

# ── Input ──
INPUT_CSV="./data/snps/snps.csv"

# ── 010: Variant scoring ──
MIN_LOG2FC=0.2              # informational only (no filtering)

# ── 015: Common-variant scoring (level 1 plot) ──
LEVEL1_WINDOW=50000         # Window in bp centred on index SNP (level 1 plot)
MAF_THRESHOLD=0.01          # gnomAD MAF cutoff for "common" variants

# ── 020: Attribution (GPU) ──
N_SHUFFLES=20               # dinucleotide-shuffle baselines for IG

# ── 025: Motif matching ──
TOMTOM_EVALUE=0.05          # E-value threshold for TOMTOM top matches
TOMTOM_FULL_THRESH=100      # E-value threshold for full rank output
TOMTOM_EXCLUDE_PREFIXES="yetfasco"   # comma-separated prefixes to exclude
MOTIF_WINDOW=20             # bp each side of SNP for motif extraction

# ── 030: Genotype boxplots ──
P2G_FDR=0.1                 # FDR cutoff for P2G links used in boxplots

# ── 050: Locus plots ──
LEVEL1_PLOT_WINDOW=${LEVEL1_WINDOW}  # level 1 plot width (bp)
LEVEL2_PLOT_WINDOW=1000              # level 2 plot width (bp)
LEVEL3_PLOT_WINDOW=100               # level 3 plot width (bp)
P2G_PLOT_FDR=0.1                     # FDR cutoff for P2G arcs on level 2
P2G_MIN_CORR=0.2                     # min |correlation| for P2G arcs
SHOW_ATAC_IN_P2G="0"

# -- 060: GWAS plot -- #
# -- 060: GWAS plot -- #
GWAS_SUMSTATS_DIR="/path/to/data/projects/hypersampling/code/ATAC/chrombpnet_analysis/data/gwas_sumstats"
CREDIBLE_SETS_PARQUET="/path/to/data/projects/hypersampling/code/ATAC/scGenetics_v3/preprocess/results/credible_sets.parquet"
GWAS_L1_WINDOW=500000    # Level 1: 500kb
GWAS_L2_WINDOW=50000     # Level 2: 50kb
GWAS_L3_WINDOW=100       # Level 3: 100bp

# ── Model parameters ──
N_FOLDS=5
INPUT_LEN=2114

# ── Conda ──
CONDA_ENV="chrombpnet"

# ── SLURM ──
SLURM_ACCOUNT_GPU="YOUR_GPU_ACCOUNT"
SLURM_ACCOUNT_CPU="YOUR_CPU_ACCOUNT"
SLURM_PARTITION_GPU="ampere"
SLURM_PARTITION_CPU="icelake-himem"
SLURM_MAIL="your-email@example.com"

SLURM_TIME_010="4:00:00"
SLURM_TIME_015="8:00:00"
SLURM_TIME_020="6:00:00"
SLURM_TIME_025="4:00:00"
SLURM_TIME_030="2:00:00"
SLURM_TIME_040="0:30:00"
SLURM_TIME_050="2:00:00"

# ── State (managed by run_pipeline.sh) ──
STATE_DIR="./.pipeline_state"

# ── Export everything ──
export PIPELINE_RESULTS REF_FASTA CHROMSIZES GTF_FILE
export BIGWIG_DIR BIGWIG_SUFFIX
export SCGENETICS_DIR P2G_DIR GEX_H5AD
export GNOMAD_VCF_DIR KG_VCF_DIR KG_POPULATION
export MOTIF_DB_MEME
export INPUT_CSV MIN_LOG2FC
export LEVEL1_WINDOW MAF_THRESHOLD
export N_SHUFFLES
export TOMTOM_EVALUE TOMTOM_FULL_THRESH TOMTOM_EXCLUDE_PREFIXES MOTIF_WINDOW
export P2G_FDR
export LEVEL1_PLOT_WINDOW LEVEL2_PLOT_WINDOW LEVEL3_PLOT_WINDOW P2G_PLOT_FDR P2G_MIN_CORR
export N_FOLDS INPUT_LEN
export CONDA_ENV STATE_DIR
export SLURM_ACCOUNT_GPU SLURM_ACCOUNT_CPU SLURM_PARTITION_GPU SLURM_PARTITION_CPU SLURM_MAIL
export SLURM_TIME_010 SLURM_TIME_015 SLURM_TIME_020 SLURM_TIME_025 SLURM_TIME_030 SLURM_TIME_040 SLURM_TIME_050
export SHOW_ATAC_IN_P2G
export GWAS_SUMSTATS_DIR CREDIBLE_SETS_PARQUET GWAS_L1_WINDOW GWAS_L2_WINDOW GWAS_L3_WINDOW
