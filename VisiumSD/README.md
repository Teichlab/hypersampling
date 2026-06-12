# Visium (standard-definition) spatial analysis

Annotation, deconvolution and niche identification for 10x Visium SD (55 um spot)
sections of multi-region human heart, plus re-analysis of public atherosclerotic
coronary artery Visium data. Supports the spatial annotation workflow and Visium
niche panels (Extended/Supplementary spatial workflow figures; valve, conduction
system and vascular niche panels) and the transmural atherosclerosis comparison
(main Fig. coronary transmural axis; \pVascBleckwehl).

Corresponds to Methods sections "Visium spatial analysis" (Structural annotation,
cell2location deconvolution, Visium data integration and niche identification,
OrganAxis spatial gradient analysis) and "Analysis of public atherosclerotic
coronary artery data".

## Pipeline

### inVAE_annotation/ (cardiac Visium niches)
1. `1_inVAE_visium_10LV_structural_annot_2024-10-21_clean.ipynb` — integrate Visium
   SD spots with inVAE (invariant covariate = expert H&E structural annotation;
   spurious covariates = sample and 10x kit chemistry); neighbours + Leiden clustering.
2. `2_Annotation_visium_inVAE_10LV_structural_annot_2024-10-22_clean2.ipynb` — annotate
   Leiden clusters into niches using cell2location abundance, structural labels and
   markers; normalise cell2location output per spot.
3. `3_inVAE_visium_fat_nerve_10LV_structural_annot_2024-10-23_clean.ipynb` — separate
   the adipose cluster, re-integrate and sub-cluster to resolve nerve and ganglia;
   merge sub-niches back into the global object.
4. `4_Visium_niche_overview_260316.ipynb` — final niche overview: per-niche cell-state
   enrichment (log2FC, FDR), heatmaps, spatial dotplots and region-resolved niche plots.

### VisiumSD_atherosclerosis/
5. `art_c2l_vis_plots.ipynb` — cell2location of public atherosclerotic/healthy coronary
   Visium (Bleckwehl 2024) against this study's snRNA-seq reference; per-spot normalised
   abundance plotted along the OrganAxis intima-to-adventitia axis, stratified by disease state.

## Inputs
- Visium SD AnnData (spots x genes), three 10x chemistries reduced to 17,987 shared genes.
- Expert manual structural (H&E) annotations per spot (Loupe Browser).
- cell2location reference signatures from the sc/snRNA-seq atlas.
- For atherosclerosis: public coronary Visium sections (Bleckwehl 2024) and per-spot
  OrganAxis radial coordinates.

## Outputs
- inVAE latent representation, Leiden clusters and final per-spot niche labels.
- Per-spot normalised cell2location cell-state abundances.
- Niche enrichment tables/heatmaps and spatial niche/abundance plots.
- Transmural cell-state abundance line plots (healthy vs atherosclerosis).

## Software
- inVAE (FinVAE/NFinVAE; n_epochs=200, lr=0.001, weight_decay=1e-4,
  latent_dim_spur=10, latent_dim_inv=10)
- cell2location
- Scanpy, AnnData, squidpy, scipy, statsmodels, matplotlib/seaborn, matplotlib-scalebar
- TissueTag + OrganAxis (surface annotation and radial/transmural gradient)

## Notes
- Notebooks are NOT end-to-end runnable; they document the analysis steps, not a
  turnkey pipeline. Paths shown as `/path/to/...`.
- inVAE notebooks carry date-stamped "clean" filenames from the original analysis.
- OrganAxis/TissueTag surface annotation itself is performed interactively and is not
  included as a script here; coordinates are consumed by the plotting notebook.
- `d2c/` is present but empty (no files for release).
- The atherosclerosis reprocessing has a PLACEHOLDER in the Methods (public data source
  and reprocessing details); only the code that exists is mapped here.
