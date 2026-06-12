# scGenetics

Allele-specific expression/accessibility and QTL mapping at GWAS variants
in single-cell multiome data.

## Directory Structure

```
project_root/
├── config.sh                  # All parameters — edit this
├── pipeline_config.py         # Python config loader + data helpers (single file)
├── run_pipeline.sh            # Launch full pipeline
├── run_stage1.sh              # SLURM: genotyping → WASP setup
├── run_stage2.sh              # SLURM: allele counting → QTL mapping
├── 000_make_env.sh            # Create the scGenetics conda environment
├── 010_genotype.py            # Genotype inference (VCF + reads)
├── 020_genotype_validation.py # Validate read-based vs VCF genotypes
├── 030_bam_qc.py              # BAM existence and read count QC
├── 040_wasp_setup.py          # WASP SNP dirs + submission scripts
├── 050_postwasp_qc.py         # Verify WASP filtering
├── 060_allele_count.py        # Per-barcode allele counting
├── 070_pseudobulk.py          # Aggregate by donor × group
├── 080_ase.py                 # Beta-binomial ASE/ASA testing
├── 090_caqtl.py               # Peak-level caQTL mapping
├── 100_eqtl.py                # eQTL mapping (P2G + proximity)
├── report_AS.py              # Interactive HTML report for ASE/ASA
│
├── data/                      # User-provided inputs
│   ├── snps/snps.csv
│   ├── bams/{donor}_gex.bam, {donor}_atac.bam
│   ├── metadata/cells.csv
│   ├── metadata/donors.csv    (optional)
│   ├── vcfs/{donor}.vcf       (optional)
│   └── p2g/                   (optional)
│
└── results/                   # Pipeline outputs (auto-created)
    ├── genotype/
    ├── genotype_validation/
    ├── bam_qc/
    ├── postwasp_qc/
    ├── wasp/
    ├── allele_counts/
    ├── pseudobulk/{level}/
    ├── ase/{level}/
    ├── caqtl/{level}/
    ├── eqtl/{level}/
    └── reports/
```

---

## Architecture Notes

**Single configuration file.** All Python scripts import from `pipeline_config.py`,
which sources `config.sh` at import time. There is no separate package directory.
All parameter names are prefixed by their step (`GENOTYPE_`, `ASE_`, `QTL_`).

**cells.csv is the single source of metadata.** Barcode-to-donor assignments and
analysis level annotations come exclusively from `./data/metadata/cells.csv`.
The pipeline never merges with `.obs` attributes from h5ad/h5mu objects, which
avoids column collisions and ensures consistent annotations across all steps.

---

## Quick Start

```bash
# 1. Create the conda environment (one-off)
sbatch 000_make_env.sh

# 2. Populate ./data/ (see Input Files below)

# 3. Edit config.sh with your paths and parameters

# 4. Run
./run_pipeline.sh              # Submit to SLURM (auto-chains stages)
./run_pipeline.sh local        # Run interactively (stage 1 only)
```

---

## Input Files

### 1. SNP table — `./data/snps/snps.csv`

CSV with one row per SNP. Must be pre-filtered to SNPs only (no indels).
Chromosome format must use `chr` prefix (e.g. `chr1`, not `1`).

| Column   | Required | Description                              |
|----------|----------|------------------------------------------|
| `chr`    | Yes      | Chromosome, e.g. `chr14`                 |
| `pos`    | Yes      | 1-based position                         |
| `ref`    | Yes      | Reference allele (single base)           |
| `alt`    | Yes      | Alternative allele (single base)         |
| `snp_id` | Yes      | Unique identifier, e.g. `chr14:23395595` |
| `pip`    | No       | Posterior inclusion probability           |
| `trait`  | No       | Associated trait/disease                  |
| `rsid`   | No       | dbSNP rsID                               |

### 2. BAM files — `./data/bams/`

One BAM per donor per modality, pre-merged across libraries and filtered
to SNP regions. Files must be indexed (`.bai`). Donor names must match
the `donor` column in `cells.csv`. ATAC BAMs are optional.

### 3. Cell metadata — `./data/metadata/cells.csv`

CSV with one row per cell barcode. **Barcodes must be unique and must match both the CB Tags in the BAM files and the .obs_names in the count and peak matrices.**

This is the single source of metadata for the entire pipeline.

| Column       | Required | Description                         |
|--------------|----------|-------------------------------------|
| `barcode`    | Yes      | Cell barcode (matching BAM CB tags) |
| `donor`      | Yes      | Donor ID (matching BAM filenames)   |
| *(any other columns)* | No | Each becomes an analysis level |

Analysis levels are auto-discovered from extra columns.
`bulk` is always included automatically.

### 4. Donor metadata — `./data/metadata/donors.csv` (optional)

CSV with one row per donor. If provided, `sex` and `age` columns are
encoded as covariates for QTL mapping (sex → 0/1, age → z-scored).

| Column  | Required | Description            |
|---------|----------|------------------------|
| `donor` | Yes      | Donor ID               |
| `sex`   | No       | "Male" or "Female"     |
| `age`   | No       | Numeric age            |

### 5–8. Expression matrix, peak matrix, VCFs, P2G, references

See `config.sh` for paths. Expression and peak matrices are `.h5ad` or
`.h5mu` files. VCFs and P2G links are optional.

---

## Configuration

Edit `config.sh` before running. All parameter names are prefixed by their
pipeline step for clarity.

### Genotyping (010)

```bash
export GENOTYPE_MIN_READS=30          # Min reads to call a genotype
export GENOTYPE_HOM_REF_THRESH=0.20   # Alt fraction ≤ this → hom ref
export GENOTYPE_HOM_ALT_THRESH=0.80   # Alt fraction ≥ this → hom alt
```

### ASE/ASA (080)

```bash
export ASE_FDR_THRESH=0.10            # FDR threshold for significance
export ASE_MIN_READS=10               # Min reads per donor to include in test
export ASE_MIN_DONOR=4                # Min qualifying donors to test a SNP
export ASE_MIN_AGREE_FRAC=0.70        # Min donor agreement to test a SNP
```

`ASE_MIN_DONOR` and `ASE_MIN_AGREE_FRAC` are applied as **pre-filters**
before the beta-binomial test, so SNPs that fail these criteria never
produce p-values and never enter FDR correction. This mirrors the
approach in QTL mapping and avoids inflating the multiple-testing burden
with underpowered or inconsistent tests. The `filter` column in
`ase_results.tsv` marks entries that additionally pass the FDR threshold.

### QTL mapping (090, 100)

```bash
export QTL_FDR_THRESH=0.10            # FDR threshold for reporting
export QTL_MIN_DONORS=5               # Min donors in a group to attempt testing
export QTL_MIN_GENOTYPES=3            # Require all 3 genotype classes
export QTL_MIN_DONORS_PER_GENOTYPE=3  # ≥3 donors in each genotype class
export QTL_MIN_CELLS_PER_DATUM=10     # Min cells per donor to count as a datum
export QTL_MIN_MEAN_GENE_COUNT=1      # Min mean raw count (eQTL expression filter)
export QTL_MIN_MEAN_FRAG_COUNT=1      # Min mean raw count (caQTL accessibility filter)
export QTL_PROXIMITY_WINDOW=2000      # bp window for proximity eQTL pairs
```

Each SNP–gene or SNP–peak pair in a cell type is tested only if all of
the following hold:

1. **Genotype representation.** At least `QTL_MIN_GENOTYPES` (3) genotype
   classes are represented, where "represented" means ≥ `QTL_MIN_DONORS_PER_GENOTYPE`
   (3) donors each having ≥ `QTL_MIN_CELLS_PER_DATUM` (10) cells in that
   cell type. Donors below the cell-count threshold are excluded from the
   regression entirely.

2. **Expression / accessibility.** The gene or peak must be detectably
   expressed: the mean raw count across donors in the highest-count
   genotype class must be ≥ `QTL_MIN_MEAN_GENE_COUNT` (eQTL) or
   `QTL_MIN_MEAN_FRAG_COUNT` (caQTL).

These filters are applied per test before regression, so they reduce both
the multiple-testing burden and the risk of spurious associations from
underpowered or noisy tests.

---

## Pipeline Flow

```
Stage 1 (run_stage1.sh):
  010 Genotype         Infer genotypes from VCF + BAM reads
  020 Validation       Compare read-based vs VCF genotypes
  030 BAM QC           Check BAM existence and read counts
  040 WASP Setup       Generate SNP dirs + SLURM array scripts
      ↓
  WASP array jobs      GEX (STAR remap) + ATAC (bwa remap)
      ↓
Stage 2 (run_stage2.sh, auto-chained):
  050 Post-WASP QC     Verify WASP filtering
  060 Allele Count     Per-barcode ref/alt counting
  070 Pseudobulk       Aggregate by donor × level × group
  080 ASE/ASA          Beta-binomial allelic imbalance testing
  090 caQTL            Peak-level accessibility QTLs
  100 eQTL             Expression QTLs (P2G + proximity)
  110–130 Reports      Interactive HTML diagnostics
```

---

## Statistical Methods

### ASE/ASA (080)

Each SNP is tested in heterozygous donors for allelic imbalance. Before
testing, each SNP × group × modality triplet is pre-filtered: it must
have ≥ `ASE_MIN_DONOR` donors with ≥ `ASE_MIN_READS` reads each, and the
donor agreement fraction (proportion of donors whose alt fraction falls on
the same side of 0.5 as the pooled estimate) must be ≥ `ASE_MIN_AGREE_FRAC`.
Triplets failing these criteria are excluded before any p-values are
computed, keeping them out of the FDR correction.

For passing triplets, two tests are run: a binomial test (baseline, treats
reads as independent coin flips against p = 0.5) and a beta-binomial
likelihood ratio test (primary, handles inter-donor overdispersion). The
alternative model fits two shape parameters (α, β); the null constrains
α = β, forcing the expected alt fraction to 0.5. The LRT statistic is
compared to χ²(df=1). FDR correction (Benjamini–Hochberg) is applied per
group × modality.

Results include a `filter` boolean column: True when `betabinom_fdr < ASE_FDR_THRESH`
(donor count and agreement are guaranteed by the pre-filter).

### QTL mapping (090, 100)

Linear regression of log-CPM expression or accessibility on genotype
(coded 0/1/2), with optional donor covariates (sex, age) removed via
Frisch–Waugh–Lovell residualisation. Regression is vectorised across all
tests per group in a single batched operation. FDR correction
(Benjamini–Hochberg) is applied per group.

---

## Reports

### ASE/ASA report — `report_AS.py`

Generates an interactive Plotly HTML report with three panels per analysis
level: ASE volcano (GEX), ASA volcano (ATAC), and a paired ASE-vs-ASA
scatter. Quality filters (`ASE_MIN_DONOR`, `ASE_MIN_AGREE_FRAC`) are
applied before plotting. Thresholds are read from `config.sh` via
`pipeline_config.py`, with CLI overrides available.

```bash
python report_AS.py --results_dir ./results
python report_AS.py --results_dir ./results --fdr 0.05 --out custom_report.html
```

---

## Outputs

Key output files and columns:

| File | Key columns |
|------|-------------|
| `ase_results.tsv` | `snp_id`, `modality`, `pooled_alt_frac`, `betabinom_pval`, `betabinom_fdr`, `donor_agree_frac`, `filter` |
| `caQTL_results.tsv` | `snp_id`, `peak_id`, `group`, `beta`, `linreg_pval`, `linreg_fdr` |
| `eQTL_results.tsv` | `snp_id`, `gene`, `source` (p2g/proximity/both), `group`, `beta`, `linreg_pval`, `linreg_fdr` |
