#!/bin/bash
#SBATCH -p ampere
#SBATCH -A team-sl2-gpu
#SBATCH --gres=gpu:1
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH --mem=64G
#SBATCH -t 12:00:00
#SBATCH -J ag_eval_best_lora16
#SBATCH -o /path/to/home/slurm-ag_eval_best_lora16-%j.out
#SBATCH -e /path/to/home/slurm-ag_eval_best_lora16-%j.err

set -eo pipefail

eval "$(conda shell.bash hook)"
conda activate heart_ag
export ONEDNN_MAX_CPU_ISA=AVX2
export MKL_VERBOSE=1
export PYTHONFAULTHANDLER=1

MODEL_DIR=/path/to/data/hypersampling/alphagenome/heart_ag/training/allCS_lora16_scaled/eval_best
HEART_AG=/path/to/data/project/hypersampling/alphagenome/heart_ag
TEST_SCRIPT=/path/to/data/projects/project/analysis/006_sequence_based_models/alphagenome/alphagenome_torch_testModel.py
ATAC_BED=$HEART_AG/heart_peaks_in_fold0_test_subsampled10perc.bed
RNA_BED=$HEART_AG/heart_coding_genes_in_fold0_test_min10cpm_min0.5Gini.bed

echo "=== Eval allCS LoRA16 SCALED best (step120k) ==="
echo "Model: $MODEL_DIR"

python $TEST_SCRIPT \
    --model-dir $MODEL_DIR \
    --atac-bed-file $ATAC_BED \
    --rna-bed-file $RNA_BED \
    --test-name eval_best

echo "=== DONE ==="
