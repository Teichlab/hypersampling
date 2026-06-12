# Variance partitioning and regional specificity of cell state composition

Quantifies the sources of variation in cell type and cell state abundance across
samples, and how regionally restricted each population is. Implements the
"Variance partitioning of cell state composition" and "Regional specificity of
cell state composition" subsections of the Methods.

## Pipeline

Single notebook, `cell_type_variance_partitioning_v2.ipynb`, run top to bottom:

1. Read `adata.obs` from the annotated global object and harmonise the
   anatomical region annotation.
2. `compute_proportions` — per sample, divide each cell type/state count by the
   sample total and arcsine-square-root transform the proportions; assemble
   sample-level covariate metadata (region, donor, sex, 10x kit, cell-vs-nucleus,
   age) and drop samples with missing covariates.
3. Variance partitioning — for each cell type and cell state, fit an OLS model of
   the transformed proportion on the covariates (categorical terms sum-coded,
   age continuous, all fixed effects), compute Type II sums of squares with
   statsmodels, and report each term's η² (= term SS / total SS), including the
   residual. Run at both the cell-state and cell-type level.
4. Diagnostic / figure plots — z-scored region-mean-proportion heatmaps,
   stacked η² variance bar plots, and per-region cell-count bars.
5. Regional specificity — compute the Gini index of each population's
   mean-proportion-per-region vector (0 = ubiquitous, 1 = restricted to one
   region) and rank populations; rendered as Gini rank plots at the cell-type
   and cell-state level.

## Inputs

- Annotated global object
  (`..._cell_state_annotated_12Nov2024___global_with_latent_variables___main.h5ad`),
  whose `obs` provides `cell_type_12Nov2024`, `cell_state_12Nov2024`,
  `sangerID`, region annotations and the donor/sex/kit/protocol/age covariates.

## Outputs

Written to `varpart_results_v2/`:

- Per-level (cell type, cell state) variance-partitioning tables (η² per
  covariate and residual).
- Sample-level proportion / transformed-proportion / z-score tables.
- Variance bar plots, z-score heatmaps, per-region cell-count bars, and Gini
  regional-specificity rank plots (PDF).

## Software

- Python: scanpy, pandas, numpy, scipy
- statsmodels (`statsmodels.formula.api`, `anova_lm` — OLS, Type II SS)
- matplotlib, seaborn

## Notes

- Not end-to-end runnable. The object path is a `/path/to/...` placeholder and
  the input `.h5ad` is not distributed.
- The leading markdown cell references the analysis design (arcsine-sqrt
  transform, Type II SS from OLS, donor as a fixed effect). The "v2" filename and
  "v3" comment reflect iterations of the approach; this notebook is the current
  version — there is no separate v1/v3 notebook in this repository.
- Reads `obs` only (`backed="r"`); no expression matrix is loaded.
