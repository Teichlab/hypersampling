# ArchR snATAC processing

Core single-nucleus ATAC-seq processing for the cardiac hypersampling atlas, run
with ArchR v1.0.2 (hg38) on Multiome fragment files. This is the upstream module
that builds the ArchR project (arrow files, peak calling, matrix exports) feeding
all downstream chromatin analyses: chromVAR motif enrichment, peak-to-gene linkage,
SCENIC+ gene regulatory networks, allele-specific accessibility and ChromBPNet /
AlphaGenome sequence models. Corresponds to the ATAC parts of the "Quality control
and preprocessing" Methods (arrow generation, QC, pseudo-bulk peak calling) and the
"Peak-to-gene linkage" Methods.

## Pipeline
Numbered scripts (`.r`) and notebooks (`.ipynb`) are run in order. The `a/b/c/d`
suffixed notebooks are sub-steps of a single logical stage.

1. `1_make_arrows.r` — `createArrowFiles` per sample from `atac_fragments.tsv.gz` (minTSS=4, minFrags=1000, TileMatrix + GeneScoreMatrix).
2. `2_make_ArchR_project.r` — build the `ArchRProject`; per-sample TSS-enrichment / log10(nFrags) QC violin plots.
3. `3_add_cell_type_annotations.ipynb` (R) — transfer paired RNA-derived `cell_type_12Nov2024` / `cell_state_12Nov2024` labels onto matched ATAC nuclei.
4. `4_peak_calling.r` — `addGroupCoverages` pseudo-bulk replicates per cell state, `addReproduciblePeakSet`, `addPeakMatrix`.
5a. `5a_make_multiome_only_RNA_object.ipynb` (Python) — subset the global RNA object to Multiome-RNA nuclei; write a simplified h5ad for import into R.
5b. `5b_add_RNA_to_ATAC_object.r` — read that RNA object (schard), align gene coordinates, `addGeneExpressionMatrix` to pair RNA with ATAC.
6. `6_export_marker_peaks.r` — `getMarkerFeatures` (Wilcoxon) differential PeakMatrix per cell type and cell state; save RDS + CSV (consumed by SCENIC+ DAR export and chromVAR hypergeometric test).
7a–7d. PeakMatrix export: `7a` peak metadata CSV; `7b` extract PeakMatrix to per-part RDS; `7c` RDS→h5ad (per part); `7d` concatenate parts to one h5ad with peak metadata.
8. `8_export_bigWigs.r` — `getGroupBW` per-cell-type coverage bigWigs.
9. `9_p2g.r` — peak-to-gene links: global `addIterativeLSI` + `addPeak2GeneLinks`, then repeated per cell type and per cell state (subsets with <50 cells skipped); export correlation tables.
10. `10_export_peak_BED.ipynb` (R) — export the consensus peak set as BED.
11. `11_backup_project.ipynb` (R) — dated `saveArchRProject` snapshot (operational backup).
12a–12c. GeneScoreMatrix export: extract→RDS (`12a`), RDS→h5ad (`12b`), concatenate parts (`12c`).
13a–13c. GeneExpressionMatrix export: extract→RDS (`13a`), RDS→h5ad (`13b`), concatenate (`13c`).
14a–14c. TileMatrix export: extract→RDS (`14a`), RDS→h5ad split across `14b_pt1/pt2/pt3` (tile matrix is large), concatenate (`14c`).

## Inputs
- Cell Ranger ARC `atac_fragments.tsv.gz` per Multiome sample (external; paths shown as `/path/to/...`).
- Global RNA h5ad with `cell_type_12Nov2024` / `cell_state_12Nov2024` annotations and a `.obs` CSV (external; from the GEX module).
- An exemplar 10x Multiome `filtered_feature_bc_matrix.h5` for RNA feature `rowRanges` (`5b`).

## Outputs
- The ArchR project (arrows, peak set, PeakMatrix, GeneScoreMatrix, GeneExpressionMatrix, TileMatrix, peak-to-gene links).
- Per-matrix concatenated `.h5ad` files and peak-set BED/metadata.
- Marker-peak RDS/CSV and bigWigs.
These feed: chromVAR (PeakMatrix + project), peak-to-gene tables, SCENIC+ (marker DARs as BED, peak/gene counts), allele-specific accessibility (consensus peak set, per-cell-type fragments) and ChromBPNet / AlphaGenome (per-cell-type pseudobulk fragments).

## Software
- ArchR v1.0.2 (hg38), R, tidyverse, BSgenome.Hsapiens.UCSC.hg38, SingleCellExperiment, schard, Seurat, HDF5Array.
- Python: scanpy, anndata, pandas, numpy, scipy, rpy2 (for RDS→h5ad conversion).

## Notes
- Notebooks are NOT end-to-end runnable: file paths are placeholders (`/path/to/...`), and they assume the prior steps' on-disk project state.
- The extract→rds2h5ad→concatenate notebook triples (GeneScore / GeneExpression / Tile / Peak) are legitimate parallel export pipelines, differing only by `MATRIX_TYPE`; the split into per-part RDS works around an RDS size limit and lets the RDS→h5ad conversions run in parallel.
- `11_backup_project.ipynb` is an operational project snapshot, not an analysis step.
- `9_p2g.r` contains commented-out alternative subsetting code and a `developing` flag; the active path is the per-cell `proj[cellsSample, ]` subset.
