# NOTCH2/NOTCH3 neighbourhood analysis

Compares NOTCH2 and NOTCH3 expression across smooth muscle cell states while
mitigating single-cell dropout, by aggregating cells into transcriptional
neighbourhoods. Underlies the NOTCH2-vs-NOTCH3 neighbourhood scatter plot
(manuscript Methods "NOTCH2/NOTCH3 neighbourhood analysis"; Fig. 4 / Supp Fig. 4
vascular NOTCH panel).

## Pipeline

1. `NOTCH.ipynb` — Leiden-cluster the SmoothMuscleCells object on the inVAE latent space (`n_neighbors=20`), tuning resolution to a mean neighbourhood size of ~50 cells; normalise/log-transform; compute mean NOTCH2 and NOTCH3 per neighbourhood; assign each neighbourhood to a dominant cell state (>75% threshold, else "Mixed"); and plot NOTCH2 vs NOTCH3 coloured by dominant state.

## Inputs

- Smooth muscle cell object with latent variables (`hypersampling_cell_type_annotated_12Nov2024___SmoothMuscleCells_with_latent_variables.h5ad`).

## Outputs

- NOTCH2-vs-NOTCH3 neighbourhood scatter plots (PDF).

## Software

- Scanpy (Leiden, igraph flavor)
- numpy, pandas, scipy, matplotlib

## Notes

- Paths are placeholders (`/path/to/...`); not end-to-end runnable.
- The neighbourhood threshold (`MIXED_THRESHOLD`) and plot aesthetics are exposed as tweakable cell-level parameters.
