#!/bin/bash
# AFCAD 643-variant ATAC scoring — LinProb step100K (manuscript model)
# -----------------------------------------------------------------------------
# Produces the ATAC variant-effect table consumed by the Phase-5 AFCAD figure:
#   submission/data/cli_output_afcad/variant_effects_on_atac.csv
#   -> 05_figures/01_plot_afcad_per_cs_scatter_25May26.ipynb
#
# PROVENANCE (vendored, do not silently edit):
#   Original CSD3 script: /rfs/.../user/.../alphagenome/user_AFCAD_linprob/run_score.sh
#     md5 409598ce24b5bd678c74d5e7014cbb54 (run 2026-05-17; CSD3 jobs 29478292 ATAC).
#   The original used --model-dir $RUN/model_dir, a directory whose best_model.pth and
#   config.json symlink to:
#     allCS_linprob_scaled/20260512_151646/checkpoint_step100000.pth  (LinProb step100K)
#   Here MODEL_DIR is set explicitly to the canonical step100K staging dir
#   eval_best_step100K/ (best_model.pth + config.json both symlink to 20260512_151646
#   step100000) so the manuscript checkpoint is unambiguous.
#   Variant list (643 SNPs, AF+CAD subset of user scGenetics_v3) is bundled at
#   submission/data/inputs_afcad/AFCAD_variant_ids.txt (md5 f17ba9448d47de1056973b6b74d06707).
# -----------------------------------------------------------------------------
set -eo pipefail
eval "$(conda shell.bash hook)"
conda activate heart_ag

SCRIPT=/path/to/data/projects/project/analysis/006_sequence_based_models/alphagenome/alphagenome_torch_variantPred.py
MODEL_DIR=/path/to/data/hypersampling/alphagenome/heart_ag/training/allCS_linprob_scaled/eval_best_step100K
VARIANT_IDS=/path/to/data/project/hypersampling/alphagenome/user_AFCAD_linprob/input/AFCAD_variant_ids.txt
OUTDIR=/path/to/data/project/hypersampling/alphagenome/user_AFCAD_linprob/output

mkdir -p "$OUTDIR"
python $SCRIPT \
    --model-dir   $MODEL_DIR \
    --modality    atac \
    --variant-ids $VARIANT_IDS \
    --outdir      $OUTDIR \
    --average-orient
echo DONE
