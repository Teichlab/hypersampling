# Gene expression module analysis (Hotspot)

Identifies coordinated gene-expression modules within individual cell types
(notably the cardiac conduction system and smooth muscle cells) using Hotspot on
the inVAE invariant latent representation. Underlies the module heatmaps, UMAP
projections and module gene dot plots in the manuscript (Methods "Gene expression
module analysis").

## Pipeline

1. `1a_submit_hotspot.ipynb` — build and submit (via SLURM/slurmer) per-cell-type Hotspot jobs on the inVAE latent space (top 5,000 HVGs, normal model, `n_counts` size factor) using the `cli_hotspot.py` CLI.
2. `1b_submit_hotspot_compartment_objects.ipynb` — same submission at the compartment level using the scVI latent space.
3. `2_SMC_analyse_hotspot_results.ipynb` — load the Smooth Muscle Cells Hotspot result (`hs.pkl`), inspect autocorrelations/local correlations, define modules across FDR thresholds and produce module plots.
4. `2_CCS_analyse_hotspot_results.ipynb` — same analysis for the Cardiac Conduction System result.
5. `hotspot_FB_analysis.ipynb` / `run_hotspot_FB.py` — fibroblast / valve-fibroblast specific run: prepares a re-embedded FB+ValveFB object and runs Hotspot (`run_hotspot_FB.py`), saving modules/scores/correlations.

## Inputs

- Per-cell-type and per-compartment cell-state-annotated objects (`hypersampling_cell_state_annotated_12Nov2024___<celltype>.h5ad`).
- inVAE invariant-latent objects (and scVI latents for compartments).
- For the FB run: `FB_ValveFB_analysed_260127.h5ad`.

## Outputs

- Hotspot result objects (`hs.pkl`) and module/score/correlation pickles per cell type.
- Module heatmaps, UMAP projections and module gene dot plots (PDF).

## Software

- Hotspot v1.1.3
- Scanpy
- session_info, scipy, seaborn, matplotlib, pickle
- g:Profiler (gprofiler-official) for module gene-set enrichment

## Notes

- Paths are placeholders (`/path/to/...`); job-submission notebooks rely on a SLURM cluster and the external `cli_hotspot.py` CLI, so are not end-to-end runnable.
- Hotspot result CSVs (module membership / gene lists) are reported in the paper's Supplementary Table and are not committed here.
- The `2_*` analysis notebooks contain an SSHFS/HPC path-detection cell preserved from the original environment.
