# Fine-tuning and variant scoring with AlphaGenome

Code accompanying the manuscript Methods subsections "Fine-tuning AlphaGenome"
and "Variant scoring with AlphaGenome". A PyTorch build of AlphaGenome is
fine-tuned on cell-state-resolved heart-atlas snATAC-seq and snRNA-seq coverage
(65 cell states, ATAC + stranded RNA), and the resulting linear-probe model is
used to score disease-associated variants for chromatin-accessibility and
gene-expression effects.

## Pipeline

Run in directory order (`01_` → `05_`). Filenames are numbered by execution order.

**01_data_prep/** — build coverage tracks, training/test region sets, and weights
1. `00_create_conda_env.sh` — create the `heart_ag` conda env (PyTorch, `alphagenome==0.6.1`, `alphagenome_pytorch`, scanpy/anndata, pyBigWig, etc.).
2. `01_load_heart_atlas_metadata.ipynb` — export cell metadata (`metadata_ag.csv`) from the global GEX atlas; import per-sample ATAC fragments into snapatac with AlphaGenome Tn5 shift (`shift_right=1`), convert to insertions, write per-sample `snapatac_atac_ag.h5ad`.
3. `02_concat_atac_snapatac.ipynb` / `02_concat_merged_helper.py` — concatenate per-sample ATAC h5ads on disk into the merged object. `02_make_gex_fragments.py` builds stranded RNA fragment files from `gex_possorted_bam.bam`.
4. `03_export_atac_bedgraphs.py`, `03_export_gex_minus_bedgraphs.py`, `03_export_gex_plus_bedgraphs.py` — export per-cell-state base-resolution bedGraphs for ATAC and stranded RNA (`gex_plus`/`gex_minus`) via `snapatac2_scooby.ex.export_coverage`. Driven on SLURM by `03_submit_export_atac.sh`, `03_submit_export_gex_minus.sh`, `03_submit_export_gex_plus.sh`.
5. `04_all_cellstates.py` — count ArchR marker-peak overlaps per AlphaGenome fold-0 interval; emit informative-interval BEDs and `heart_allCS_fold0_train_peak_stats.csv`. `04_build_train_bed_4to1_min10.py` builds the actually-used training BED (41,694 train intervals + 3× the 18,462 min-10 informative intervals = 97,080 rows, shuffled seed=42). Submitted via `04_submit_data_prep_allCS.sh`.
6. `05_alphagenome_torch_weights.ipynb` — convert released AlphaGenome `model_fold_0.safetensors` to `model_fold_0.pt`.
7. `06_create_test_set.py` — build held-out test sets: ATAC peaks in fold-0 TEST (≥524 kb from train, chromosome-bound-safe, 10% subsample) and protein-coding genes in TEST (CPM ≥10, CV ≥0.5).
8. `07_allCS_prepare.py` — convert bedGraphs to bigWigs, compute per-track non-zero means, emit `heart_allCS_track_metadata.csv` and `heart_allCS_track_nonzero_means.csv`. `07_make_scaled_bigwigs_allCS.sh` (array-driven by `07_rescale_bigwigs.sh`) CPM/RPM-scales each track to a fixed library size and writes scaled bigWigs; `07_recompute_nonzero_means_allCS.py` recomputes length-weighted non-zero means on the scaled set in the format expected by the fine-tuning script.

**02_training/** — fine-tune two adaptation strategies (calls external `alphagenome_torch_finetune.py`)
1. `01_train_lora16_scaled.sh` — LoRA rank-16 (α=16) on Q/V projections, 524,288-bp input.
2. `02_train_lora16_resume.sh` — resume the LoRA run from the latest checkpoint.
3. `03_train_linprob_scaled.sh` — linear probe (frozen backbone, output heads only), 1,048,576-bp input. Produces the manuscript model.
4. `04_train_linprob_resume.sh` — resume the linear-probe run.

**03_evaluation/** — held-out test evaluation (calls external `alphagenome_torch_testModel.py`)
1. `01_eval_best_lora16.sh` — evaluate the best LoRA16 checkpoint on the fold-0 test peak/gene sets.
2. `02_eval_best_linprob.sh` — evaluate the linear-probe step-100K checkpoint (the manuscript model).
3. `03_plot_training_trajectories_25May26.ipynb` — plot validation loss, ATAC and RNA Pearson-r trajectories for LoRA16 vs linear probe (**Supplementary Fig. 5g**).

**04_variant_scoring/** — score variants with the fine-tuned linear-probe model (calls external `alphagenome_torch_variantPred.py`)
1. `01_score_afcad_step100K_atac.sh` — ATAC effects via `CenterMaskScorer(atac, width=501, diff_log2_sum)`, RC-averaged → `variant_effects_on_atac.csv`.
2. `01b_score_afcad_step100K_rna.sh` — RNA effects via `GeneMaskLFCScorer(rna_seq, mode=body)`, RC-averaged → `variant_effects_on_rna_seq.csv`.
3. `02_track_refalt_helper.py` — standalone helper rendering REF/ALT + signed-Δ genome-browser tracks for a variant from a cached `.npz` prediction (inspection utility).
4. `03_reproduce_linprob_step100K_25May26.ipynb` — validate matched-cell-type predicted allelic fraction against observed chromBPNet ATAC allelic imbalance; matched-vs-other-cell-type paired error (**Supplementary Fig. 5h–j**).

**05_figures/**
1. `01_plot_afcad_avs_per_cs_zscore.py` — per-cell-state ATAC-z vs RNA-z scatter for AF / CAD / AVS (disease-level summary; **Supplementary Fig. 5p**).
2. `02_plot_genome_tracks.ipynb` — strand-aware predicted ATAC/RNA track figures (REF, ALT, Δ) at rs2979489/RBPMS and rs1706003/ATP13A3 (**Fig. 5f–g**, **Supplementary Fig. 5l–m**).
3. `03_plot_lollipop.ipynb` — per-gene predicted expression-effect lollipop tracks over 1-Mb windows, per cell type (**Fig. 5f–g lowermost**, **Supplementary Fig. 5l–m**).

## Inputs

- Heart atlas objects: global GEX h5ad (`hypersampling_..._12Nov2024___global*.h5ad`), per-sample snapatac fragment/h5ad files.
- ArchR cell-state marker peaks (`FDR0.1_LFC0.5_rescue500` BEDs) and the all-peaks BED/CSV.
- AlphaGenome fold-0 genome partition (via `alphagenome.data.fold_intervals`) and released `model_fold_0.safetensors` weights.
- References: GRCh38 FASTA, `GRCh38_v32_filtered.gtf`, `hg38.chrom.sizes`.
- Variant scoring: `AFCAD_variant_ids.txt` (643 SNPs), observed chromBPNet allelic-imbalance set, `lineage.json` (cell-state→cell-type groups).

## Outputs

- Per-cell-state scaled bigWigs + `nonzero_means`/`track_metadata` CSVs → fine-tuning inputs.
- Training/validation/test region BEDs.
- Fine-tuned LoRA16 and linear-probe checkpoints (linear probe = manuscript model).
- Held-out evaluation metrics; training-trajectory figure (Supp. Fig. 5g).
- Per-variant ATAC/RNA raw-score CSVs → variant effect matrices, validation figures (Supp. Fig. 5h–j), predicted-track and lollipop figures (Fig. 5f–g; Supp. Fig. 5l–m, 5p).

## Software

- Python 3.12, PyTorch (CUDA 12.8 build), `alphagenome==0.6.1`, `alphagenome_pytorch` (PyTorch port used for fine-tuning), `snapatac2_scooby` (snapatac-scooby).
- numpy, scipy, pandas, anndata, scanpy, pyranges, pyBigWig, safetensors, triton, matplotlib, seaborn, adjustText.
- `bedGraphToBigWig` (UCSC) for bedGraph→bigWig conversion.
- AdamW optimisation, lr 5e-5, weight decay 0.1, cosine schedule (500 warm-up), max grad norm 1.0, batch size 1; AlphaGenome composite multinomial loss (positional/count weights 5.0/1.0); checkpoints every 10,000 steps.

## Notes

- All filesystem paths are `/path/to/...` placeholders; the code is **not runnable end-to-end** as released.
- The fine-tuning, evaluation and variant-scoring SLURM scripts call three external driver scripts that are **not included** in this directory: `alphagenome_torch_finetune.py`, `alphagenome_torch_testModel.py`, `alphagenome_torch_variantPred.py` (a PyTorch AlphaGenome fork). The notebooks in 04/05 consume cached prediction outputs (`.npz`, per-gene/per-cell-state TSVs) produced by those CLIs rather than re-running the model.
- `03_export_gex_plus_bedgraphs.py` was reconstructed verbatim from a heredoc block in the original gex_plus SLURM submitter (the logic for `03_submit_export_gex_plus.sh` is inlined there); both are kept for parity with the gex_minus path.
- `04_build_train_bed_4to1_min10.py` reproduces (by verified row-count math) the actual training BED whose original ad-hoc generator was not preserved.
- SLURM `#SBATCH -A` account codes and a collaborator name in two notebook documentation cells (04/05) reflect the original compute environment and authorship; they are provenance, not active configuration.
