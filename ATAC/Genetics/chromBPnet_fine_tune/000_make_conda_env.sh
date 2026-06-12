#!/bin/bash
# ==============================================================================
000_make_conda_env.sh — Create the ChromBPNet conda environment
# ==============================================================================
# Run interactively (not as batch job)

conda create -n chrombpnet python=3.9 bedtools ucsc-bedgraphtobigwig meme htslib -y
conda activate chrombpnet

pip install chrombpnet
pip install modisco-lite
pip install macs2
pip install pyBigWig
pip install pysam
pip install lxml
pip install scanpy
pip install plotly
pip install pyarrow

# Verify
chrombpnet --help
echo "Setup complete."
