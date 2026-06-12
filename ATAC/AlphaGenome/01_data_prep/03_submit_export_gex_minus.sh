#!/bin/bash
#SBATCH -p icelake-himem
#SBATCH -A YOUR_CPU_ACCOUNT
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 76
#SBATCH -t 12:00:00
#SBATCH -J gex_minus
#SBATCH -o /path/to/home/slurm-gex_minus-%j.out
#SBATCH -e /path/to/home/slurm-gex_minus-%j.err

set -eo pipefail

SRC_DIR=/path/to/data/heart_team_data/snapatac
RDS_STAGING=/rds/user/user/hpc-work/hypersampling/alphagenome/snapatac_bySample_staging
RDS_MERGED=/rds/user/user/hpc-work/hypersampling/alphagenome/snapatac_merged_5Apr26
RFS_MERGED=/path/to/data/project/hypersampling/alphagenome/snapatac_merged_5Apr26
METADATA=/path/to/data/project/hypersampling/alphagenome/metadata_ag.csv
SCRIPTS=/path/to/data/project/hypersampling/alphagenome/scripts

mkdir -p $RDS_STAGING $RDS_MERGED

eval "$(conda shell.bash hook)"
conda activate snapatac_scooby

# --- Step 1: Copy per-sample gex_minus h5ad to Lustre ---
echo "=== Step 1: Copy gex_minus per-sample to Lustre ==="

LIBS=$(python3 -c "
import pandas as pd
cell_anno = pd.read_csv('$METADATA', index_col=0)
for lib in cell_anno['combinedID'].unique():
    print(lib)
")

TOTAL=$(echo "$LIBS" | wc -l)
echo "Libraries: $TOTAL"

COUNT=0
for LIB in $LIBS; do
    COUNT=$((COUNT+1))
    DEST=$RDS_STAGING/$LIB
    SRC_FILE=$SRC_DIR/$LIB/snapatac_gex_minus.h5ad
    DEST_FILE=$DEST/snapatac_gex_minus.h5ad
    if [ -f "$DEST_FILE" ]; then
        echo "[$COUNT/$TOTAL] $LIB: already copied"
        continue
    fi
    mkdir -p $DEST
    echo "[$COUNT/$TOTAL] Copying $LIB..."
    cp $SRC_FILE $DEST_FILE
done
echo "Copy done"

# --- Step 2: Concat ---
echo "=== Step 2: Concat gex_minus ==="
python3 -c "
import os
import anndata as ad
import pandas as pd

input_dir = '$RDS_STAGING'
output_dir = '$RDS_MERGED'
metadata_csv = '$METADATA'
target_file = 'snapatac_gex_minus.h5ad'

cell_anno = pd.read_csv(metadata_csv, index_col=0, low_memory=False)
libraries = pd.Series(cell_anno['combinedID'].unique())
print(f'Libraries: {len(libraries)}', flush=True)

# Get uns from first library
adata = ad.read_h5ad(f'{input_dir}/{libraries.iloc[0]}/{target_file}')
uns_dir = adata.uns.copy()
del adata

# Concat
h5ad_paths = [f'{input_dir}/{lib}/{target_file}' for lib in libraries]
out_path = f'{output_dir}/{target_file}'
ad.experimental.concat_on_disk(h5ad_paths, out_path)

# Add uns back
adata = ad.read_h5ad(out_path)
adata.uns = uns_dir
adata.write_h5ad(out_path)
print(f'Written: {out_path} ({adata.n_obs} cells)', flush=True)
"

echo "=== Step 3: Copy to RFS ==="
cp $RDS_MERGED/snapatac_gex_minus.h5ad $RFS_MERGED/snapatac_gex_minus.h5ad
ls -lh $RFS_MERGED/snapatac_gex_minus.h5ad

echo "=== Step 4: Export bedGraphs ==="
python $SCRIPTS/export_gex_minus_bedgraphs_v3.py

echo "=== DONE ==="
