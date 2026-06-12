# chromVAR motif enrichment

Transcription-factor motif activity from the snATAC peak matrix of the Multiome
atlas, computed with chromVAR as implemented in ArchR (hg38). Implements the
"Motif enrichment analysis (chromVAR)" Methods. Two motif collections are run as
separate sub-pipelines: **cisbp/** (the cisBP collection bundled with ArchR, from
which the RUNX1 result is taken — Fig. 4e ranked RUNX1 deviation scatter) and
**JASPAR2024/** (the human CORE collection of JASPAR2024, from which the PITX2
result is taken — Fig. 3b PITX2 motif accessibility). Both operate on the ArchR
project produced by the `ArchR/` module.

## Pipeline

### cisbp/ (cisBP, ArchR built-in motif set)
1. `1_add_cisbp_annotations.ipynb` (R) — `addMotifAnnotations(motifSet="cisbp")`, `addDeviationsMatrix`, extract MotifMatrix, save RDS + CSV.
2. `2_export_chromVAR_matrices.ipynb` (R) — read the saved MotifMatrix RDS and re-export assays/rowData/colData as CSV for the Python side.
3. `3_chromVAR_matrices_to_adata.ipynb` (Python) — assemble the CSVs (deviations, z, obs, var) into an `.h5ad`.
4a. `4a_hypergeometric_test.ipynb` (R) — `peakAnnoEnrichment` hypergeometric test of motif enrichment within per-cell-type and per-cell-state marker peaks.
4b. `4b_hypergeometric_plot.ipynb` (Python) — clustermaps and ranked TF-enrichment plots of the hypergeometric results.
5. `5_clustermaps.ipynb` (Python) — median per-cell-state deviation clustermaps (raw and scaled).
6. `6_RUNX1_rankplot.ipynb` (Python) — per-cell-state median deviation, ≥30-cell states; ranked RUNX1 motif scatter coloured by parent cell type (Fig. 4e) plus top-TF heatmaps.

### JASPAR2024/ (JASPAR2024 CORE human, supplied as a custom motif set)
1. `1_inspect_JASPAR2024_and_cisBP_motifs.ipynb` (R) — compare PITX-family PWMs between cisBP and JASPAR2024 (motivates using the JASPAR2024 PITX2 motif).
2a. `2a_add_JASPAR2024_annotations.ipynb` (R) — load JASPAR2024 CORE human PWMs from the bundled `JASPAR2024.sqlite`; `addMotifAnnotations(motifPWMs=..., cutOff=5e-5, width=8)`.
2b. `2b_run_chromVAR.ipynb` (R) — `addDeviationsMatrix` for the JASPAR2024 motif annotation.
2c. `2c_extract_save_chromVAR.ipynb` (R) — extract the MotifMatrix, save RDS.
2d. `2d_export_chromVAR_matrices_as_csv.ipynb` (R) — export assays/rowData/colData as CSV.
3. `3_chromVAR_matrices_to_adata.ipynb` (Python) — assemble CSVs into an `.h5ad`.
4. `4_clustermaps.ipynb` (Python) — median per-cell-state deviation clustermaps.
6. `6_analysis.ipynb` (Python) — per-cell-state median deviation (≥30-cell states); PITX-family rank plots / heatmaps, including the PITX2 result (Fig. 3b).

## Inputs
- The ArchR project from the `ArchR/` module (consensus peak set + PeakMatrix).
- Marker-peak RDS files from `ArchR/6_export_marker_peaks.r` (used by `cisbp/4a`).
- `JASPAR2024.sqlite` — the JASPAR2024 R-package database (referenced by relative path; not shipped here, obtained from the JASPAR2024 Bioconductor package).

## Outputs
- Per-collection chromVAR deviation / z-score matrices (RDS, CSV and concatenated `.h5ad`).
- Per-cell-state median-deviation summaries and the ranked motif figures (RUNX1 → Fig. 4e; PITX2 → Fig. 3b).

## Software
- chromVAR (Schep et al. 2017) as implemented in ArchR v1.0.2 (hg38), R, tidyverse, BSgenome.Hsapiens.UCSC.hg38, SingleCellExperiment, Matrix; JASPAR2024 + TFBSTools + universalmotif for the JASPAR2024 sub-pipeline.
- Python: scanpy, anndata, pandas, numpy, scipy, seaborn, matplotlib.

## Notes
- Notebooks are NOT end-to-end runnable: file paths are placeholders (`/path/to/...`) and steps assume the saved ArchR project and intermediate RDS/CSV outputs.
- JASPAR2024 has an intentional numbering gap (no step 5); ordering is 1, 2a–2d, 3, 4, 6.
- `cisbp/2_export_chromVAR_matrices.ipynb` re-exports the MotifMatrix CSVs from the saved RDS; this is a standalone re-export of the same data written in step 1, kept so the Python side can be re-run independently.
- `cisbp/4a/4b` are a motif-in-marker-peak hypergeometric enrichment (supplementary to the chromVAR deviation analysis described in the Methods).
- Several notebooks retain embedded figure (PNG) outputs.
