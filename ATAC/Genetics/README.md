# Cardiac GWAS variant interpretation (ATAC genetics)

Code accompanying the manuscript's genetic analyses of cardiovascular GWAS
variants in single-nucleus Multiome (snRNA-seq + snATAC-seq) data from the
heart atlas. The three sub-pipelines below take fine-mapped GWAS credible-set
variants and (i) test them for allele-specific accessibility/expression, (ii)
fine-tune cell-type-resolved ChromBPNet sequence models, and (iii) apply those
models to score, attribute, and visualise variant effects.

These directories correspond to the Methods subsections "GWAS summary
statistics and fine-mapping", "Allele-specific accessibility analysis",
"Fine-tuning ChromBPNet", "Variant scoring with ChromBPNet", and "Nucleotide
contribution and motif attribution".

## Sub-pipelines

- [`ASA/`](ASA/README.md) — Allele-specific accessibility/expression. Donor
  genotyping, WASP allelic remapping, per-barcode allele counting, donor ×
  cell-type/cell-state pseudobulk, and beta-binomial allelic-imbalance testing,
  plus caQTL/eQTL mapping. `ASA/preprocess/` retrieves Open Targets fine-mapped
  credible sets and prepares SNP, BAM, metadata and VCF inputs. (Methods:
  "GWAS summary statistics and fine-mapping", "Allele-specific accessibility
  analysis"; Fig. 5a; Supp. Fig. S5.)
- [`chromBPnet_fine_tune/`](chromBPnet_fine_tune/README.md) — Trains
  cell-type-resolved ChromBPNet models from ArchR pseudobulk fragments (MACS2
  peaks, GC-matched negatives, shared Tn5-bias model, 5-fold CV), then computes
  DeepSHAP contributions and runs TF-MoDISco/TOMTOM. Pipeline adapted from the
  Human Development Multiomic Atlas (HDMA,
  https://github.com/GreenleafLab/HDMA). (Methods: "Fine-tuning ChromBPNet".)
- [`chromBPNet_apply/`](chromBPNet_apply/README.md) — Applies the trained
  models to candidate SNPs: REF/ALT scoring (log2FC, JS divergence, predicted
  ALT fraction), 50 kb common-variant scoring with 1000G LD, integrated-gradients
  attribution with TOMTOM motif matching, observed-vs-predicted ASA benchmarking,
  and multi-level locus/GWAS plots. (Methods: "Variant scoring with ChromBPNet",
  "Nucleotide contribution and motif attribution"; Fig. 5d; Supp. Fig. S5g,h.)

Typical order: `ASA/` (and its `preprocess/`) produces the candidate-SNP set and
observed ASA results; `chromBPnet_fine_tune/` trains the models; and
`chromBPNet_apply/` consumes both to score and visualise variants.

## Software

Each sub-pipeline ships its own conda-environment recipe and `config.sh`:

- `ASA/000_make_env.sh` — samtools, bwa, STAR, pysam, scanpy/mudata, scipy,
  statsmodels, plotly. Also requires WASP.
- `chromBPnet_fine_tune/000_make_conda_env.sh` — chrombpnet, modisco-lite,
  MACS2, plus a separate ArchR R environment for fragment extraction.
- `chromBPNet_apply/` — tensorflow, pysam, pyBigWig, scanpy, plus TOMTOM (MEME
  suite) on `$PATH`.

External references/data used across the pipelines: GRCh38 (Cell Ranger ARC
2020-A), Open Targets Platform fine-mapped credible sets, gnomAD v4.1, 1000
Genomes Phase 3, JASPAR 2024, and GWAS Catalog harmonised summary statistics.

## Notes

- **Not end-to-end runnable.** This code is provided as the manuscript
  code-availability reference, not as a turnkey package. Notebooks in
  `ASA/preprocess/` are exploratory and were run interactively.
- **Path placeholders.** Absolute paths have been replaced with `/path/to/...`
  placeholders; edit each `config.sh` for your environment. SLURM account names,
  partitions, and `--mail-user` values are environment-specific and must be set
  before submitting jobs.
- **Candidate-SNP table.** The 655-SNP input table (`data/snps/snps.csv`,
  referenced by `chromBPNet_apply/` and `ASA/`) is published as a Supplementary
  Table of the manuscript rather than committed here; populate `data/snps/`
  from that table to reproduce the variant analyses.
- **User-provided inputs.** Several inputs are intentionally not committed and
  must be supplied by the user, including `chromBPnet_fine_tune/cell_types.tsv`
  (the multi-cell-type dispatch manifest) and the large reference/data files
  named in each `config.sh`.
- See each sub-pipeline's own `README.md` for detailed inputs, parameters and
  outputs.
