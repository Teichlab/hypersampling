# Cell-cell communication analysis (CellPhoneDB)

Infers ligand-receptor communication within the coronary artery niche from the
single-nucleus RNA-seq atlas, between smooth muscle and endothelial cell states.
Underlies the coronary-niche CellPhoneDB dot plot and ligand/receptor expression
dot plot (Supplementary Fig. 4 vascular CCI panels; manuscript Methods
"Cell-cell communication analysis (CellPhoneDB)").

## Pipeline

1. `1_cpdb_download_and_build_DB.ipynb` — download the CellPhoneDB v5.0.0 database and build the local `.zip` database file.
2. `2_statistical.ipynb` — subset the atlas to the niche SMC/EC states, normalise, write counts/metadata/microenvironments inputs, and run the statistical-inference method (1,000 permutations, 10% expression threshold, P<0.05, seed 42).
3. `3_DEG.ipynb` — (alternative DEG-prefiltered run) compute per-state DEGs and write a DEGs file for a DEG-based CellPhoneDB analysis.
4. `4_analysis_statistical.ipynb` — load the statistical-method results and plot interaction-score clustermaps, significant-interaction heatmaps and queried signalling axes with ktplotspy.
5. `5_SMCCorArt_gex_dotplots.ipynb` — Scanpy dot plot of the ligand/receptor genes (NOTCH, BMP, HGF-MET, SLIT-ROBO, TGFb) scaled per gene across niche cell states.

## Inputs

- Cell-state-annotated global atlas object (`hypersampling_cell_state_annotated_12Nov2024___global_with_latent_variables___main.h5ad`).
- CellPhoneDB v5.0.0 database (built in step 1).

## Outputs

- CellPhoneDB input files (`counts.h5ad`, `metadata.tsv`, `microenvironments.tsv`) and statistical-method result tables (means, pvalues, significant_means, interaction_scores, deconvoluted) written under `statistical/` and `DEG/`.
- Dot plots / heatmaps (PDF) for the manuscript figures.

## Software

- CellPhoneDB v5.0.0
- ktplotspy
- Scanpy
- pandas, seaborn, matplotlib

## Notes

- Paths are placeholders (`/path/to/...`); notebooks are not end-to-end runnable.
- `3_DEG.ipynb` is the DEG-prefiltered variant of the analysis; the statistical-method run (steps 2/4) is the one reported. Both are retained.
- Local `db/`, `statistical/` and `DEG/` input/output directories are not committed.
