# RUNX1 manipulation in cultured human VSMCs

scRNA-seq analysis of RUNX1 perturbation (siRNA knockdown and lentiviral
overexpression) in primary human vascular smooth muscle cells, including a custom
transgene reference for direct quantification of the lentiviral cassette. Also
contains the in-vivo smooth muscle cell cell-cycle/proliferation analysis.
Underlies the RUNX1 perturbation figure (knockdown/overexpression DE, cycling
fraction, mCherry-dose response, in-vivo SMC module scoring) and the vascular SMC
proliferation panel. Manuscript Methods: "RUNX1 manipulation in cultured human
VSMCs" (with subsections "Custom transgene reference and read mapping" and
"Single-cell RNA-seq analysis of RUNX1 perturbation") and "Cell cycle scoring".

## Pipeline

### mapping/ — custom transgene reference and read mapping

1. `01_extract_transgenes.py` — read the SnapGene plasmid maps (RUNX1c-IRES-mCherry OE and mCherry-only empty vector) with `snapgene_reader`, reconstruct the 4,179 bp transcribed cassette across the plasmid origin, validate CDS start/stop codons and mCherry-WPRE identity between constructs, and write `transgene.fa` + `transgene.gtf`.
2. `02_mkref.sh` — concatenate the transgene contig with GRCh38-2024-A FASTA/GTF and build the combined reference with `cellranger mkref` (v9.0.1) via SLURM.
3. `03_check_custom_genome.sh` — sanity-check the built reference (contig present, GTF features, STAR index, metadata).
4. `04_run_multi.sh` — write `cellranger multi` config CSVs for both GEM wells (SITTA5, SITTB9; four OCM-barcoded conditions each) and submit (custom reference, `include-introns=false`, `create-bam=true`).

### analysis/ — donor demultiplexing, denoising, QC and downstream analysis

5. `010_demultiplex.ipynb` — souporcell SNP-based donor demultiplexing (2 clusters/library) and sex assignment via XIST and Y-chromosome genes; writes `demultiplex.csv` (shared by all downstream notebooks).
6. `050_cellbender_make_adata_v2.ipynb` — merge CellBender-denoised matrices, filter to souporcell singlets, attach donor/condition labels; writes `postcellbender_demuxed_v2.h5ad`.
7. `060_qc_v2.ipynb` — concatenate the OCM libraries, flag within-donor doublets with Scrublet, apply QC filters (1,000-10,000 genes, >2,000 UMIs, <5% mito); writes `postQC_v2.h5ad`.
8. `070_analysis_v8.ipynb` — scVI latent, Leiden (res 0.8) and UMAP; mCherry+ gating of transduced cells; cell-cycle scoring; pseudobulk DE with PyDESeq2 via pertpy; g:Profiler enrichment; mCherry-dose OLS trend (dose-responsive vs switch-like); and scoring of in-vivo Hotspot SMC modules in the perturbation data.

### cellcycle/ — in-vivo smooth muscle cell proliferation

9. `1_score_cell_cycle.ipynb` — in-vivo atlas analysis: define proliferating SMCs by detection of MKI67/TOP2A/CDK1, compute per-sample proliferating fractions per SMC state (>=200 cells), fit a binomial GLM (statsmodels, arterial SMC reference) for odds ratios, and additionally score Regev-lab cell-cycle genes / inspect proliferation in spatial (bin2cell) data.

## Inputs

- mapping: SnapGene plasmid maps (`RUNX126363-mCherry.dna`, `mCherry.dna`; not committed), GRCh38-2024-A reference, sequencing FASTQs.
- analysis: CellRanger `multi` outputs, souporcell `clusters.tsv`/`ambient_rna.txt`, CellBender-denoised matrices (v2), scVI latent object, and the in-vivo SmoothMuscleCells Hotspot module CSV.
- cellcycle: in-vivo `hypersampling_cell_state_annotated_12Nov2024___SmoothMuscleCells.h5ad`, its inVAE latent, `regev_lab_cell_cycle_genes.txt`, and a VisiumHD bin2cell object.

## Outputs

- Custom reference (`transgene.fa`, `transgene.gtf`, combined FASTA/GTF, `GRCh38_plus_transgenes/`).
- `demultiplex.csv`, denoised/QC'd anndata objects, DE / enrichment / classification tables, and perturbation figures.
- In-vivo SMC proliferation odds-ratio table and plots.

## Software

- Cell Ranger v9.0.1 (`mkref`, `multi`), STAR
- snapgene_reader
- souporcell, CellBender (`remove-background`)
- Scrublet, Scanpy, scVI, PyDESeq2, pertpy, g:Profiler (gprofiler-official), Hotspot
- statsmodels (binomial GLM, cellcycle), numpy, pandas, scipy, seaborn, matplotlib

## Notes

- Paths are placeholders (`/path/to/...`); shell/SLURM scripts and notebooks are not end-to-end runnable.
- `regev_lab_cell_cycle_genes.txt` is intentionally retained.
- Superseded versioned notebooks removed: `020_cellbender_make_adata.ipynb`, `030_qc.ipynb` and `040_analysis.ipynb` are the v1 pipeline, fully replaced by the parallel v2/v8 chain (`050`/`060`/`070`); the v2 chain reads only from `010`'s `demultiplex.csv` and the v2 CellBender matrices, never from any v1 output. `010_demultiplex.ipynb` is shared by both chains and retained.
- CellBender and scVI training are run externally (described in Methods); their run scripts are not part of this notebook set.
- Hotspot SMC module membership and DE/enrichment result tables are reported in the paper's Supplementary Table.
- The plasmid `.dna` sequence files referenced by `01_extract_transgenes.py` are not committed.
