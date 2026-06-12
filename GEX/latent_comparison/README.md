# Annotation robustness assessment

Tests whether the cell type and cell state annotations defined in the inVAE
latent space are recoverable from an independent embedding, implementing the
"Annotation robustness assessment" subsection of the Methods. This is the code
behind the cross-validated kNN recovery accuracies reported in the manuscript
(panel e: global cell-type accuracy and per-cell-type cell-state accuracies in
the scVI vs inVAE latent spaces).

## Pipeline

Single notebook, `latent_similarity.ipynb`, run top to bottom:

1. Load the annotated global object and, for each cell type, the matched counts
   object plus its scVI and inVAE latent representations; attach the two latents
   as `obsm["scVI"]` and `obsm["inVAE"]`.
2. For the global object and each cell-type subset, run 5-fold cross-validated
   kNN classification (`k = 15`, scikit-learn) in each latent space to measure
   how well inVAE-derived labels (cell type globally, cell state within subsets)
   are recovered; subsets over 50,000 cells are stratified-subsampled to 50,000
   (seed 42).
3. Compute the mean Jaccard overlap of each cell's 15 nearest neighbours between
   the scVI and inVAE latents as a label-independent structural-similarity
   measure.
4. Summarise: pivot per-subset accuracies wide, run a paired Wilcoxon
   signed-rank test (inVAE vs scVI), and plot the comparison.

## Inputs

- Annotated global object
  (`..._cell_state_annotated_12Nov2024___global_with_latent_variables___main.h5ad`),
  with `cell_type_12Nov2024` and `cell_state_12Nov2024` labels.
- Per-cell-type counts objects (`COUNTS_DIR`).
- Per-cell-type scVI and inVAE latent `.h5ad` files (`LATENT_DIR`), produced by
  the integration array jobs in `../annotation`. (CardiacConductionSystem uses
  the `n_layers2` scVI variant.)

## Outputs

- `embedding_comparison_results/embedding_comparison_metrics.csv` — per-subset
  per-embedding kNN accuracy, kNN Jaccard overlap, cell/label counts.
- Summary comparison figure (scVI vs inVAE recovery accuracy) and the paired
  Wilcoxon statistic.

## Software

- Python: scanpy, pandas, numpy, scipy
- scikit-learn (`KNeighborsClassifier`, `NearestNeighbors`, `cross_val_score`)
- matplotlib, seaborn
- Embeddings produced upstream with inVAE and scVI (see `../annotation`).

## Notes

- Not end-to-end runnable. Object/latent directory paths are `/path/to/...`
  placeholders and the input `.h5ad` objects are not distributed.
- Requires the per-cell-type inVAE and scVI latents to have been generated first
  by the integration step in `../annotation`.
- The notebook's leading markdown cell records draft Methods/Results text; the
  authoritative wording is in the manuscript.
