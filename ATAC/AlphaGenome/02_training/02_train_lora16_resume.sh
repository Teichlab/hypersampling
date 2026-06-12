#!/bin/bash
#SBATCH -p ampere
#SBATCH -A YOUR_GPU_ACCOUNT
#SBATCH --gres=gpu:1
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 32
#SBATCH --mem=250G
#SBATCH -t 24:00:00
#SBATCH -J ag_lora16_scaled_resume
#SBATCH -o /path/to/home/slurm-ag_lora16_scaled_resume-%j.out
#SBATCH -e /path/to/home/slurm-ag_lora16_scaled_resume-%j.err

set -eo pipefail

eval "$(conda shell.bash hook)"
conda activate heart_ag

HEART_AG=/path/to/data/project/hypersampling/alphagenome/heart_ag
FINETUNE_SCRIPT=/path/to/data/projects/project/analysis/006_sequence_based_models/alphagenome/alphagenome_torch_finetune.py
GENOME=/path/to/data/resources/GRCh38_v32_modified.fa
PRETRAINED_WEIGHTS=/path/to/data/resources/alphagenome_v1_torch/model_fold_0.pt

# === SCALED inputs ===
BIGWIG_DIR=$HEART_AG/bigwigs_allCS_scaled
NONZERO_MEANS_CSV=$HEART_AG/heart_allCS_track_nonzero_means_scaled.csv

TRAIN_BED=$HEART_AG/heart_allCS_fold0_train_fullGenome_upsampled4to1_with_min10_marker_peaks.bed
VALID_BED=$HEART_AG/heart_allCS_fold0_valid_min10_marker_peaks.bed
CHECKPOINT_DIR=/path/to/data/hypersampling/alphagenome/heart_ag/training/allCS_lora16_scaled

# Find latest checkpoint
LATEST_CKPT=$(ls -t $CHECKPOINT_DIR/20*/checkpoint_step*.pth 2>/dev/null | head -1)
if [ -z "$LATEST_CKPT" ]; then
    echo "ERROR: No checkpoint found under $CHECKPOINT_DIR"; exit 1
fi
echo "Resuming from: $LATEST_CKPT"

ATAC_BWS=$(ls $BIGWIG_DIR/atac_HS.*.bw | tr '\n' ' ')
GEX_BWS=$(ls $BIGWIG_DIR/gex_plus_HS.*.bw $BIGWIG_DIR/gex_minus_HS.*.bw | tr '\n' ' ')

echo "=== AlphaGenome allCS LoRA16 512Kb SCALED RESUME ==="

python $FINETUNE_SCRIPT \
    --mode lora \
    --modality atac --bigwig $ATAC_BWS \
    --modality rna_seq --bigwig $GEX_BWS \
    --modality-weights atac:1.0,rna_seq:1.0 \
    --genome $GENOME \
    --lr 5e-5 \
    --weight-decay 0.1 \
    --lora-rank 16 \
    --lora-alpha 16 \
    --gradient-accumulation-steps 1 \
    --pretrained-weights $PRETRAINED_WEIGHTS \
    --train-bed $TRAIN_BED \
    --val-bed $VALID_BED \
    --sequence-length 524288 \
    --resolutions 1 \
    --save-every-steps 10000 \
    --track-means-csv $NONZERO_MEANS_CSV \
    --log-every 50 \
    --warmup-steps 500 \
    --rc-prob 0.5 \
    --output-dir $CHECKPOINT_DIR \
    --epochs 3 \
    --resume $LATEST_CKPT

echo "=== DONE ==="
