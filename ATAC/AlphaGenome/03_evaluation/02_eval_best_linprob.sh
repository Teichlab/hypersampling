#!/bin/bash
#SBATCH -p ampere
#SBATCH -A team-sl2-gpu
#SBATCH --gres=gpu:1
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH -J ag_eval_linprob_step100K
#SBATCH -o /path/to/home/slurm-ag_eval_linprob_step100K-%j.out
#SBATCH -e /path/to/home/slurm-ag_eval_linprob_step100K-%j.err

# Held-out (fold-0 test) evaluation of the MANUSCRIPT LinProb checkpoint = step100K
# (allCS_linprob_scaled/20260512_151646/checkpoint_step100000.pth), via the
# eval_best_step100K/ staging dir (best_model.pth + config.json symlink to step100K).
# Run as CSD3 job 30279147 (COMPLETED 10:02:35, 2026-06-09). Held-out result:
#   RNA count r 0.8439 / ATAC count r 0.7058 / RNA region 0.3881 / ATAC region 0.4668
#   / RNA 1bp 0.5397 / ATAC 1bp 0.4702
# (step100K is essentially identical to the val_loss-min step60k checkpoint on held-out:
#  step60k = RNA 0.8439 / ATAC 0.7034 — no degradation from continued training.)

set -eo pipefail

eval "$(conda shell.bash hook)"
conda activate heart_ag
export ONEDNN_MAX_CPU_ISA=AVX2
export PYTHONFAULTHANDLER=1

MODEL_DIR=/path/to/data/hypersampling/alphagenome/heart_ag/training/allCS_linprob_scaled/eval_best_step100K
HEART_AG=/path/to/data/project/hypersampling/alphagenome/heart_ag
TEST_SCRIPT=/path/to/data/projects/project/analysis/006_sequence_based_models/alphagenome/alphagenome_torch_testModel.py
ATAC_BED=$HEART_AG/heart_peaks_in_fold0_test_subsampled10perc.bed
RNA_BED=$HEART_AG/heart_coding_genes_in_fold0_test_min10cpm_min0.5Gini.bed

echo "=== Eval allCS LinProb SCALED step100K (manuscript model) ==="
echo "Model: $MODEL_DIR"

python $TEST_SCRIPT \
    --model-dir $MODEL_DIR \
    --atac-bed-file $ATAC_BED \
    --rna-bed-file $RNA_BED \
    --test-name eval_best_step100K

echo "=== DONE ==="
