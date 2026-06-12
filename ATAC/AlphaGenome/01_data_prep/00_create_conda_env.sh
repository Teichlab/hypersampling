#!/bin/bash
#SBATCH -p icelake-himem
#SBATCH -A YOUR_CPU_ACCOUNT
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 4
#SBATCH -t 2:00:00
#SBATCH -J create_env
#SBATCH -o /path/to/home/slurm-create_env-%j.out
#SBATCH -e /path/to/home/slurm-create_env-%j.err

set -eo pipefail

eval "$(conda shell.bash hook)"

ENV_NAME=heart_ag

echo "=== Creating conda env: $ENV_NAME ==="
conda create -n $ENV_NAME python=3.12 -y

conda activate $ENV_NAME

echo "=== Installing PyTorch ==="
pip install torch --index-url https://download.pytorch.org/whl/cu128

echo "=== Installing alphagenome ==="
pip install alphagenome==0.6.1

echo "=== Installing alphagenome-pytorch ==="
# Copy package from existing alphagenome_torch env
AG_TORCH_SITE=/path/to/data/miniconda3/envs/alphagenome_torch/lib/python3.12/site-packages
HEART_SITE=$(python -c "import site; print(site.getsitepackages()[0])")
cp -r $AG_TORCH_SITE/alphagenome_pytorch $HEART_SITE/
cp -r $AG_TORCH_SITE/alphagenome_pytorch-0.3.0.dist-info $HEART_SITE/ 2>/dev/null || true
cp -r $AG_TORCH_SITE/alphagenome_research $HEART_SITE/ 2>/dev/null || true
echo "  Copied alphagenome_pytorch to $HEART_SITE"

echo "=== Installing bioinformatics packages ==="
pip install numpy scipy pandas anndata scanpy pyranges pyBigWig
pip install safetensors triton
pip install matplotlib seaborn

echo "=== Installing Jupyter kernel ==="
pip install ipykernel
python -m ipykernel install --user --name $ENV_NAME --display-name "$ENV_NAME"

echo "=== Verifying ==="
python -c "
from alphagenome.data import fold_intervals
import pyranges
import scanpy
import torch
print('All imports OK')
print(f'PyTorch: {torch.__version__}')
print(f'CUDA available: {torch.cuda.is_available()}')
"

echo "=== DONE ==="
