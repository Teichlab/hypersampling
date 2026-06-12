#!/bin/bash
#SBATCH -p icelake-himem
#SBATCH -A YOUR_CPU_ACCOUNT
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 2
#SBATCH -t 1:00:00
#SBATCH -J make_scGenetics_env
#SBATCH -e ./logs/%x.e%A
#SBATCH -o ./logs/%x.o%A

set -eo pipefail
eval "$(conda shell.bash hook)"
mkdir -p logs

# Create env with Python 3.12
conda create -n scGenetics python=3.12 -y
conda activate scGenetics

# Bioinformatics tools (bioconda)
conda install -c conda-forge -c bioconda \
    samtools bwa star pysam -y

# Scientific Python stack (conda-forge)
conda install -c conda-forge \
    pandas numpy scipy statsmodels matplotlib \
    scanpy plotly mudata anndata h5py pytables python-kaleido pypdf -y

# Verify
echo ""
echo "=== Installed tools ==="
which samtools && samtools --version | head -1
which bwa && bwa 2>&1 | head -3
which STAR && STAR --version
python -c "import pysam; print(f'pysam {pysam.__version__}')"
python -c "import scanpy; print(f'scanpy {scanpy.__version__}')"
python -c "import mudata; print(f'mudata {mudata.__version__}')"
python -c "import scipy; print(f'scipy {scipy.__version__}')"
echo ""
conda env list
