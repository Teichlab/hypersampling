# Visium HD analysis

Single-cell reconstruction, annotation and transmural smooth-muscle programme
analysis of 10x Visium HD (2 um bin) sections of human heart and great vessels.
Supports the Visium HD pulmonary-vein panels (main Fig. multi-modal pulmonary
vein; Fig. main3e transmural smooth-muscle NMF programmes).

Corresponds to Methods section "Visium HD analysis" (bin2cell segmentation,
TACCO annotation, transmural smooth-muscle programmes).

## Pipeline

### b2c/ (bin2cell single-cell segmentation)
1. `bin2cell_no1_HE_prob-thresh-evaluate.ipynb` — read 2 um bins + high-res H&E,
   segment nuclei with StarDist `2D_versatile_he` across probability thresholds.
2. `bin2cell_no2_GEX_prob-thresh-evaluate.ipynb` — complementary segmentation of a
   Gaussian-smoothed total-counts image with StarDist `2D_versatile_fluo`.
3. `bin2cell_no3_joint-HE-GEX-labels.ipynb` — choose thresholds (H&E 0.03, GEX default),
   expand H&E labels, salvage cells from GEX labels, aggregate 2 um bins into per-cell
   profiles; export bin- and cell-level AnnData.
   (`b2c.sh` = GNU-parallel/SLURM submission wrapper for batch segmentation.)

### TACCO/ (reference annotation and integration)
4. `1_make_tacco_reference.ipynb` — build a combined reference (atlas snRNA-seq
   downsampled to <=5000/type + confidently-labelled Visium HD cells); region-irrelevant
   types excluded.
5. `2_tacco_annotate_and_split.ipynb` — TACCO optimal-transport annotation
   (`multi_center`=5), assign each cell its top cell type, drop cells with <100 genes.
6. `3_scVI_submit.ipynb` — write the scVI command for HPC submission (sample batch key;
   counts/MT/ribo continuous covariates; 20 latent dims).
7. `4_manual_annotation.ipynb` — Leiden/UMAP on scVI latent; marker-based cluster
   annotation; resolve arterial / coronary-artery / arteriolar smooth muscle; CellTypist
   cell-state transfer from the atlas.
8. `5_imputation.ipynb` — label remaining unannotated cells by a weighted spatial +
   expression k-NN vote (assigned only at >=40% weighted agreement).
   (`celltypist_hierachical_model_prediction.ipynb` = two-tier coarse-then-fine
   CellTypist label-transfer variant.)

### transmural/
9. `transmural.ipynb` — define a 0-to-1 luminal-to-adventitial coordinate for pulmonary
   vein bin2cell cells; bin wall smooth-muscle cells (20 bins), pseudobulk, NMF (k=2)
   into synthetic (luminal) vs contractile (adventitial) programmes; z-scored gene heatmaps.

## Inputs
- Space Ranger (v3.0.0) 2 um bin output + high-resolution H&E per sample.
- sc/snRNA-seq atlas reference (cell types and states).
- Loupe-annotated structural surfaces (luminal/adventitial) for the transmural sample.

## Outputs
- Per-cell segmented AnnData (bin2cell) with merged H&E/GEX labels.
- TACCO cell-type assignments, scVI latent space, manual cell-type and CellTypist
  cell-state labels, imputed labels.
- Transmural coordinate, NMF factor weights/loadings and per-cell factor scores; programme
  gene heatmaps.

## Software
- bin2cell; StarDist (`2D_versatile_he`, `2D_versatile_fluo`)
- TACCO (`multi_center`=5)
- scVI; CellTypist
- scikit-learn (NMF: n_components=2, random_state=42, max_iter=1000; k-NN imputation)
- Scanpy, AnnData, scipy (KDTree), statsmodels, numpy/pandas, matplotlib/seaborn

## Notes
- Notebooks are NOT end-to-end runnable; they document the steps. Paths shown as
  `/path/to/...`; sample IDs (e.g. HEA_AD14880301/00) are donor-safe.
- `bin2cell_no1`/`no2` are parameterised threshold-evaluation templates (SAMPLE set per run).
- `celltypist_hierachical_model_prediction.ipynb` has a few empty/exploratory cells but is
  retained as the hierarchical label-transfer variant.
- `b2c.sh` and the scVI submit step assume an HPC scheduler (placeholder email in `b2c.sh`).
