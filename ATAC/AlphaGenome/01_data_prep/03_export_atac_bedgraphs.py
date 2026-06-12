#!/usr/bin/env python
"""
Export ATAC bedGraphs per cell_state from snapatac_merged_5Apr26.
v3: Faithfully follows 003_forref.ipynb approach.
"""
import os, gc, time
import numpy as np
import pandas as pd
import anndata as ad
import snapatac2_scooby as sp

WORK_DIR = '/path/to/data/project/hypersampling/alphagenome'
INPUT_H5AD = '/rds/user/user/hpc-work/hypersampling/alphagenome/snapatac_merged_5Apr26/snapatac_atac_ag_shift.h5ad'
METADATA_CSV = f'{WORK_DIR}/metadata_ag.csv'
OUTPUT_DIR = f'{WORK_DIR}/bigwigs_lvl4_5Apr26/'
TMP_DIR = '/rds/user/user/hpc-work/hypersampling/alphagenome/tmp/'
MIN_CELLS = 50

os.makedirs(OUTPUT_DIR, exist_ok=True)
os.makedirs(TMP_DIR, exist_ok=True)

# --- Load metadata ---
print('Loading metadata...', flush=True)
cell_anno = pd.read_csv(METADATA_CSV, index_col=0)

# --- Load h5ad ---
print('Reading h5ad with anndata...', flush=True)
t0 = time.time()
atac = ad.read_h5ad(INPUT_H5AD)
print(f'Loaded: {atac.shape}, took {time.time()-t0:.1f}s', flush=True)
print(f'uns keys: {list(atac.uns.keys())}', flush=True)
print(f'obsm keys: {list(atac.obsm.keys())}', flush=True)

# --- Subset cell_anno to cells in h5ad, then merge ---
print('Merging metadata...', flush=True)
cell_anno = cell_anno.loc[atac.obs_names, :]
atac.obs = pd.merge(atac.obs, cell_anno, left_index=True, right_index=True, how='left')
print(f'obs columns: {list(atac.obs.columns)}', flush=True)

# --- Filter cell types with >= MIN_CELLS after merge ---
cell_counts = cell_anno['cell_type_12Nov2024'].value_counts()
cts2include = cell_counts.index[cell_counts >= MIN_CELLS].copy()
cell_anno = cell_anno[cell_anno['cell_type_12Nov2024'].isin(cts2include)].copy()
print(f'Cell types to process: {len(cts2include)}', flush=True)

# --- Process each cell_type, export grouped by cell_state ---
for ct in cts2include:
    print(f'\n=== {ct} ===', flush=True)
    t1 = time.time()

    atac_sub = atac[atac.obs['cell_type_12Nov2024'] == ct].copy()
    print(f'  cells: {atac_sub.n_obs}', flush=True)

    if atac_sub.n_obs == 0:
        print(f'  Skipping: no cells', flush=True)
        continue

    # Check which cell_states in this cell_type are already done
    states_in_ct = atac_sub.obs['cell_state_12Nov2024'].unique()
    all_done = all(
        os.path.exists(os.path.join(OUTPUT_DIR, f'atac_HS.{s}.bedGraph'))
        for s in states_in_ct
    )
    if all_done:
        print(f'  Skipping: all states already done', flush=True)
        del atac_sub
        gc.collect()
        continue

    # Create fragment_single per subset (as in 003_forref)
    atac_sub.obsm['fragment_single'] = atac_sub.obsm['insertion'].astype(np.int32)

    sp.ex.export_coverage(
        atac_sub,
        groupby='cell_state_12Nov2024',
        bin_size=1,
        out_dir=OUTPUT_DIR,
        output_format='bedgraph',
        normalization=None,
        n_jobs=-1,
        max_frag_length=None,
        suffix='.bedGraph',
        prefix='atac_HS.',
        tempdir=TMP_DIR,
    )
    print(f'  export done: {time.time()-t1:.1f}s', flush=True)

    del atac_sub
    gc.collect()

print('\nALL DONE', flush=True)
