# ChromBPNet variant interpretation pipeline

Interprets GWAS SNPs with allele-specific accessibility (ASA) using ChromBPNet models. Every SNP in the input CSV proceeds through all steps — there is no filtering.

## Pipeline overview

```text
Input CSV (snps.csv)
  → 010_score_variants.py     REF/ALT ChromBPNet predictions
  ├→ 015_score_region.py      Common variants (gnomAD) in 50kb + LD (1000G)
  ├→ 020_attribution.py       Integrated-gradients attribution (GPU)
  │   └→ 025_motif_match.py   TOMTOM motif matching + TF expression lookup
  ├→ 040_asa_scatter.py       Observed ASA vs predicted log2FC scatter
  ├→ 050_locus_plots.py       Three-level locus visualisation
  └→ 060_locus_plot_gwas.py   Three-level GWAS-context locus plots
030_genotype_boxplots.py      Expression by genotype (independent, P2G-linked genes)
```

## Dependency graph

```text
010 ──→ 015 ──┐
  │ ──→ 020 ──┤
  │     └→ 025┤
  │           ↓
  │ ──→ 040  050, 060
030           (independent)
```

Steps 015, 020, and 030 can run in parallel after 010 completes. Step 025 waits for 020. Steps 050 and 060 wait for 015, 020, and 025. Step 060 additionally requires pre-downloaded GWAS summary statistics (see Setup).

## Input

CSV with columns:

| Column | Meaning |
|---|---|
| `snp_id_full` | e.g. `chr3:38725824:A_T` (1-based) |
| `level` | Annotation key, e.g. `cell_type_12Nov2024` |
| `group` | Cell type name, e.g. `VentricularCardiomyocytes` |
| `pooled_alt_frac` | ASA ALT fraction (optional, for concordance + scatter) |
| `log2fc` | Observed ASA log2FC (optional, for scatter plot) |

Internal folder names use 0-based positions: `chr3_38725823_A_T`.

## Steps

### 010 — Score variants

Scores REF and ALT sequences with the cell-type-specific ChromBPNet fold ensemble. Saves predicted profiles, log-counts, and metadata.

### 015 — Score common variants + LD

For each index SNP, queries gnomAD for common variants (MAF ≥ 1%) in a large window (default 50 kb), scores each with ChromBPNet, and computes LD (r²) with the index SNP using 1000 Genomes Phase 3 data. This produces the data for level-1 plots.

### 020 — Attribution

Integrated-gradients attribution averaged over dinucleotide-shuffled baselines and forward/reverse-complement. Saves raw and projected attribution arrays for both REF and ALT.

### 025 — Motif matching

Extracts the attribution-derived motif around the SNP, runs TOMTOM against the configured motif database, and looks up matched-TF expression in the GEX h5ad.

### 030 — Genotype boxplots

For each SNP in a peak with P2G-linked genes above the FDR threshold, plots gene expression by genotype (REF/REF, REF/ALT, ALT/ALT) with Spearman correlation. Independent of model predictions.

### 040 — ASA scatter

Scatter plot comparing observed ASA log2FC (x) against predicted ChromBPNet log2FC (y), coloured by cell type, with Pearson and Spearman correlations.

### 050 — Three-level locus plots

Three figures per variant × cell type:

**Level 1** (default 50 kb):
- Track 1: Common-variant scatter. Y = predicted log2FC. Alpha proportional to LD (r²) with the index SNP. Index SNP highlighted as gold diamond.
- Track 2: Gene annotations (strand arrows, introns, exons).
- Pale blue zone marks the level-2 window.

**Level 2** (default 1 kb):
- Track 1: ATAC BigWig for all groups under the same annotation key. Focal cell type at bottom, others sorted by similarity.
- Track 2: Predicted REF/ALT accessibility profiles.
- Track 3: Predicted ALT−REF delta.
- Track 4: P2G links with correlation coefficient and distance to TSS. Links below the FDR cutoff are not shown.
- Track 5: Gene annotations.
- Pale blue zone marks the level-3 window.

**Level 3** (default 100 bp):
- Track 1: Predicted ALT−REF delta.
- Track 2: Allelic ATAC pileup (from het-donor BAMs).
- Track 3: Allelic ATAC delta (ALT−REF).
- Track 4: REF nucleotide attribution (sequence logo).
- Track 5: ALT nucleotide attribution (sequence logo).
- Track 6: Δ attribution (ALT − REF).

### 060 — GWAS locus plots

Three figures per variant × cell type, integrating GWAS summary statistics with ChromBPNet predictions and allele-specific accessibility.

**Level 1** (default 500 kb):
- GWAS manhattan scatter (-log10(p)), blue for background SNPs, red for 95% credible set SNPs. Index SNP labelled with variant ID and PIP.
- Gene annotations (broad biotype filter including lincRNA, antisense).
- P2G arc tracks — one per ASA cell type with significant links. Arcs coloured by correlation coefficient (bwr colormap).

**Level 2** (default 50 kb):
- ATAC BigWig tracks for all cell types, similarity-ordered (focal at bottom).
- GWAS scatter coloured by ChromBPNet predicted log2FC. Index SNP with gold outline.
- Pale blue zone on ATAC tracks marks the Level 3 window.

**Level 3** (default 100 bp):
- Allelic ATAC pileup (REF/ALT superimposed).
- ∆ ATAC observed (ALT − REF counts).
- ∆ ATAC predicted (ALT − REF log2FC, bar chart).
- REF attribution (sequence logo).
- ∆ attribution (ALT − REF, sequence logo).

Requires GWAS summary statistics and credible sets parquet (see Setup).

## Setup

### 1. One-off: 1000 Genomes for LD

```bash
bash setup_1kg.sh /path/to/1000genomes/
# Then set KG_VCF_DIR in config.sh
```

If 1000G data is unavailable, the pipeline still runs — level-1 plots show all variants at uniform alpha.

### 2. Dependencies

The conda environment needs: tensorflow, pysam, pyBigWig, numpy, pandas, scipy, scanpy, matplotlib. TOMTOM from the MEME suite must be on `$PATH` for step 025.

### 3. GWAS summary statistics (for step 060)

Step 060 requires GWAS summary statistics and a credible sets parquet file.

**Credible sets:** Download from OpenTargets Platform (see notebook `010_get_credible_set_SNPs`). Set the path in `config.sh`:

```bash
CREDIBLE_SETS_PARQUET="/path/to/credible_sets.parquet"
```

**Summary statistics:** Use the helper script to download harmonised summary statistics from the GWAS Catalog for the champion studies (one per trait):

```bash
# From a node with internet access (login node):
python download_gwas_sumstats.py --outdir ./data/gwas_sumstats --snps ./data/snps/snps.csv

# If wget can't find the files (they use .h.tsv.gz extension), download manually:
#   wget -P GCST.../raw/ <FTP_URL>/<study>.h.tsv.gz
# Then index:
python download_gwas_sumstats.py --outdir ./data/gwas_sumstats --index-only --snps ./data/snps/snps.csv
```

The champion studies are defined in `CHAMPION_STUDIES` at the top of `download_gwas_sumstats.py`. The script standardises columns, sorts, bgzips, tabix-indexes, and validates that all ASA SNPs are present.

### 4. Configuration

Edit `config.sh` with your paths. Key settings:

```bash
PIPELINE_RESULTS="..."       # ChromBPNet trained-model directory
REF_FASTA="..."               # hg38 reference FASTA
GTF_FILE="..."                 # Gene annotation GTF
BIGWIG_DIR="..."               # ArchR GroupBigWigs directory
BIGWIG_SUFFIX="..."            # BigWig filename suffix (auto-discovered)
SCGENETICS_DIR="..."           # scGenetics pipeline directory
P2G_DIR="..."                  # Peak-to-gene links
GEX_H5AD="..."                 # Gene expression h5ad
GNOMAD_VCF_DIR="..."           # gnomAD v4.1 per-chromosome VCFs
KG_VCF_DIR="..."               # 1000 Genomes Phase 3 VCFs
MOTIF_DB_MEME="..."            # Motif database for TOMTOM
INPUT_CSV="./data/snps/snps.csv"

LEVEL1_PLOT_WINDOW=50000       # Level 1 plot width (bp)
LEVEL2_PLOT_WINDOW=1000        # Level 2 plot width (bp)
LEVEL3_PLOT_WINDOW=100         # Level 3 plot width (bp)
MAF_THRESHOLD=0.01             # gnomAD MAF for common variants
P2G_FDR=0.1                   # FDR for genotype boxplots
P2G_PLOT_FDR=0.1               # FDR for P2G arcs in plots
```

## Running

```bash
# Full SLURM pipeline
bash run_pipeline.sh

# Local execution (no SLURM)
bash run_pipeline.sh --local

# Resume from a specific step
bash run_pipeline.sh --from 020
bash run_pipeline.sh --from 050

# Individual steps
source config.sh
python 010_score_variants.py
python 015_score_region.py
python 020_attribution.py
python 025_motif_match.py
python 030_genotype_boxplots.py
python 040_asa_scatter.py
python 050_locus_plots.py --workers 12
python 060_locus_plot_gwas.py
```

## Output structure

```text
results/
  <level>/<cell_type>/variants/<chr>_<pos0>_<ref>_<alt>/
    ref_profile.npy              010: predicted REF profile
    alt_profile.npy              010: predicted ALT profile
    ohe_ref.npy, ohe_alt.npy     010: one-hot encoded sequences
    metadata.json                010: variant metadata + scores
    region_variants.tsv          015: common variants + LD + predictions
    shap_ref.npy, shap_alt.npy   020: raw attribution (L, 4)
    shap_ref_projected.npy       020: projected attribution (L, 4)
    shap_alt_projected.npy       020: projected attribution (L, 4)
    motif_query.meme             025: query motif for TOMTOM
    tomtom_results/              025: TOMTOM output
    motif_matches.tsv            025: parsed match summary
    tf_expression.tsv            025: matched-TF expression
    genotype_boxplots/<gene>.pdf 030: expression by genotype
    locus_plots/
      level1.pdf                 050: 50 kb overview
      level2.pdf                 050: 1 kb detail
      level3.pdf                 050: 100 bp zoom
    gwas_locus_plots/
      gwas_level1.pdf            060: 500 kb GWAS manhattan + P2G
      gwas_level2.pdf            060: 50 kb ATAC + GWAS×ChromBPNet
      gwas_level3.pdf            060: 100 bp allelic + attribution
  010_score/batch/<timestamp>/summary.csv
  015_region/batch/<timestamp>/summary.csv
  020_attribution/batch/<timestamp>/summary.csv
  025_motif/batch/<timestamp>/summary.csv
  030_boxplots/batch/<timestamp>/summary.csv
  040_asa_scatter/batch/<timestamp>/
    asa_vs_predicted.pdf
    asa_vs_predicted_data.csv
  050_locus/batch/<timestamp>/summary.csv
  060_gwas_locus/batch/<timestamp>/summary.csv
```
