# Differential abundance analysis (Milo) — valve fibroblast ageing

Quantifies age-associated changes in aortic-valve (AV) fibroblast composition
with Milo differential abundance on the inVAE latent space. Underlies the
valve-fibroblast ageing beeswarm / neighbourhood-graph plots (manuscript Methods
"Differential abundance and differential expression analysis"; Fig. 2 ageing
panels and Supp Fig. 2).

## Pipeline

1. `AV_FB_aging_analysis_milo.ipynb` — subset valve fibroblasts to the AV region, build a kNN graph on the inVAE embedding, sample neighbourhoods (Milo via Pertpy), count cells per donor, test differential abundance across age with an edgeR negative-binomial GLM (`~age`), annotate neighbourhoods by majority cell state, and plot the neighbourhood graph and a custom beeswarm.

## Inputs

- Valve fibroblast object with latent variables (`hypersampling_cell_type_annotated_12Nov2024___ValveFibroblasts_with_latent_variables.h5ad`).

## Outputs

- Milo neighbourhood-graph and beeswarm plots (PDF), plus UMAP embeddings coloured by age / cell state.

## Software

- Pertpy v1.0.3 (Milo)
- edgeR (negative-binomial GLM solver)
- Scanpy, anndata, numpy, pandas
- plotnine (custom beeswarm), matplotlib

## Notes

- Paths are placeholders (`/path/to/...`); not end-to-end runnable.
- Pseudobulk differential-expression / GSEA result tables associated with the ageing analysis are reported in the paper's Supplementary Table and are not committed here.
- A label typo (`ValveFibrobalstsImmune`) is corrected to `ValveFibroblastsImmune` in-notebook.
