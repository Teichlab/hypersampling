#!/bin/bash
#SBATCH -p icelake-himem
#SBATCH -A YOUR_CPU_ACCOUNT
#SBATCH -N 1
#SBATCH -n 1
#SBATCH -c 76
#SBATCH -t 12:00:00
#SBATCH -J gex_plus
#SBATCH -o /path/to/home/slurm-gex_plus-%j.out
#SBATCH -e /path/to/home/slurm-gex_plus-%j.err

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

# --- Step 1: Copy per-sample gex_plus h5ad to Lustre ---
echo "=== Step 1: Copy gex_plus per-sample to Lustre ==="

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
    SRC_FILE=$SRC_DIR/$LIB/snapatac_gex_plus.h5ad
    DEST_FILE=$DEST/snapatac_gex_plus.h5ad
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
echo "=== Step 2: Concat gex_plus ==="
python3 -c "
import os
import anndata as ad
import pandas as pd

input_dir = '$RDS_STAGING'
output_dir = '$RDS_MERGED'
metadata_csv = '$METADATA'
target_file = 'snapatac_gex_plus.h5ad'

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
cp $RDS_MERGED/snapatac_gex_plus.h5ad $RFS_MERGED/snapatac_gex_plus.h5ad
ls -lh $RFS_MERGED/snapatac_gex_plus.h5ad

echo "=== Step 4: Export bedGraphs ==="
python3 << 'PYEOF'
import os, gc, time
import numpy as np
import pandas as pd
import anndata as ad
import snapatac2_scooby as sp

WORK_DIR = '/path/to/data/project/hypersampling/alphagenome'
INPUT_H5AD = '/rds/user/user/hpc-work/hypersampling/alphagenome/snapatac_merged_5Apr26/snapatac_gex_plus.h5ad'
METADATA_CSV = f'{WORK_DIR}/metadata_ag.csv'
OUTPUT_DIR = f'{WORK_DIR}/bigwigs_lvl4_5Apr26/'
TMP_DIR = '/rds/user/user/hpc-work/hypersampling/alphagenome/tmp/'
MIN_CELLS = 50

os.makedirs(OUTPUT_DIR, exist_ok=True)
os.makedirs(TMP_DIR, exist_ok=True)

print('Loading metadata...', flush=True)
cell_anno = pd.read_csv(METADATA_CSV, index_col=0)

print('Reading gex_plus h5ad...', flush=True)
t0 = time.time()
gex_plus = ad.read_h5ad(INPUT_H5AD)
print(f'Loaded: {gex_plus.shape}, took {time.time()-t0:.1f}s', flush=True)

gex_plus.obs_names = gex_plus.obs_names.str.replace("-", "_", n=1)
gex_plus.obs = pd.merge(gex_plus.obs, cell_anno, left_index=True, right_index=True, how='left')
print(f'Cells with annotation: {gex_plus.obs["cell_type_12Nov2024"].notna().sum()}', flush=True)

cell_counts = cell_anno['cell_type_12Nov2024'].value_counts()
cts2include = cell_counts.index[cell_counts >= MIN_CELLS].copy()

for ct in cts2include:
    print(f'\n=== {ct} ===', flush=True)
    t1 = time.time()
    gex_plus_sub = gex_plus[gex_plus.obs['cell_type_12Nov2024'] == ct].copy()
    print(f'  cells: {gex_plus_sub.n_obs}', flush=True)
    if gex_plus_sub.n_obs == 0:
        continue
    states_in_ct = gex_plus_sub.obs['cell_state_12Nov2024'].unique()
    all_done = all(os.path.exists(os.path.join(OUTPUT_DIR, f'gex_plus_HS.{s}.bedGraph')) for s in states_in_ct)
    if all_done:
        print(f'  Skipping: all states already done', flush=True)
        del gex_plus_sub; gc.collect(); continue
    sp.ex.export_coverage(gex_plus_sub, groupby='cell_state_12Nov2024', bin_size=1, out_dir=OUTPUT_DIR,
        output_format='bedgraph', normalization=None, n_jobs=-1, max_frag_length=None,
        suffix='.bedGraph', prefix='gex_plus_HS.', tempdir=TMP_DIR)
    print(f'  export done: {time.time()-t1:.1f}s', flush=True)
    del gex_plus_sub; gc.collect()

print('\nALL DONE', flush=True)
PYEOF

echo "=== DONE ==="
