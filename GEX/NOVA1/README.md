# Characterisation of NOVA1-expressing endothelial states

Defines the transcriptional signature of the three NOVA1 endothelial cell (EC)
states relative to other EC states, controlling for the prep-method (cell vs
nuclei) and ambient atrial-cardiomyocyte confounds, and assesses regional and
cell-type specificity of NOVA1. Underlies the NOVA1 EC signature dot plot,
volcano, and the NOVA1 cell-type x region heatmap (manuscript Methods
"Characterisation of NOVA1-expressing endothelial states"; vascular EC
supplementary figure).

## Pipeline

1. `NOVA1_explore.ipynb` — subset ECs and re-normalise; reject the "stress" immediate-early/heat-shock signature as a cell-vs-nuclei artefact (restrict to nuclei); reject atrial-cardiomyocyte genes as ambient contamination (restrict to atrial nuclei); compute the per-state DE (each NOVA1 state vs non-NOVA1 atrial ECs, `rank_genes_groups`, Wilcoxon, BH) and intersect to the shared core programme; run g:Profiler enrichment against an expressed-gene background; and quantify NOVA1 regional confinement (RA/SAN) and cell-type specificity across the atlas.

## Inputs

- Cell-state-annotated global atlas object (`hypersampling_cell_state_annotated_12Nov2024___global_with_latent_variables___main.h5ad`).

## Outputs

- NOVA1 shared-core dot plots, NOVA1-Venous volcano, and NOVA1 cell-type x region heatmap / violins (PDF, in-notebook).

## Software

- Scanpy
- gprofiler-official (g:Profiler)
- numpy, pandas, scipy, seaborn, matplotlib

## Notes

- Paths are placeholders (`/path/to/...`); the object is read in backed mode and the notebook is not end-to-end runnable.
- This is an exploratory notebook: it documents two candidate signatures tested and rejected as technical artefacts, and embeds the draft Results/Methods LaTeX in trailing cells.
