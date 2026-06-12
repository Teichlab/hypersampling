#!/bin/bash
# AFCAD 643-variant RNA-seq scoring — LinProb step100K (manuscript model)
# -----------------------------------------------------------------------------
# Produces the RNA variant-effect table consumed by the Phase-5 AFCAD figure:
#   submission/data/cli_output_afcad/variant_effects_on_rna_seq.csv
#   -> 05_figures/01_plot_afcad_per_cs_scatter_25May26.ipynb (sense-strand filtered there)
#
# PROVENANCE (vendored, do not silently edit):
#   Original CSD3 script: /rfs/.../user/.../alphagenome/user_AFCAD_linprob/run_score_rna.sh
#     md5 782e5d1e1f002932cf2ee71dfd25860b (run 2026-05-17; CSD3 jobs 29496599 RNA).
#   --model-dir resolves to allCS_linprob_scaled/20260512_151646/checkpoint_step100000.pth
#   (LinProb step100K); set explicitly to eval_best_step100K/ here (see ATAC script header).
#   Variant list bundled at submission/data/inputs_afcad/AFCAD_variant_ids.txt
#   (643 SNPs, md5 f17ba9448d47de1056973b6b74d06707).
#   NOTE: --average-orient performs reverse-complement averaging of sequence predictions;
#   it does NOT collapse the gex_plus/gex_minus strand tracks, so the downstream notebook
#   still applies sense-strand (track_strand_sign == gene_strand) filtering.
# -----------------------------------------------------------------------------
set -eo pipefail
eval "$(conda shell.bash hook)"
conda activate heart_ag

SCRIPT=/path/to/data/projects/project/analysis/006_sequence_based_models/alphagenome/alphagenome_torch_variantPred.py
MODEL_DIR=/path/to/data/hypersampling/alphagenome/heart_ag/training/allCS_linprob_scaled/eval_best_step100K
VARIANT_IDS=/path/to/data/project/hypersampling/alphagenome/user_AFCAD_linprob/input/AFCAD_variant_ids.txt
OUTDIR=/path/to/data/project/hypersampling/alphagenome/user_AFCAD_linprob/output_rna

mkdir -p "$OUTDIR"
python $SCRIPT \
    --model-dir   $MODEL_DIR \
    --modality    rna_seq \
    --variant-ids $VARIANT_IDS \
    --outdir      $OUTDIR \
    --average-orient
echo DONE
