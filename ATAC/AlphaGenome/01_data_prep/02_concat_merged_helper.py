#!/usr/bin/env python
"""
Concat snapatac_atac_ag_shift.h5ad from Lustre staging.
v3: All I/O on Lustre (RDS). Skip reference_sequences verification.
"""
import os
import anndata as ad
import pandas as pd

# --- Paths (all on Lustre) ---
input_dir = '/rds/user/user/hpc-work/hypersampling/alphagenome/snapatac_bySample_staging'
output_dir = '/rds/user/user/hpc-work/hypersampling/alphagenome/snapatac_merged_5Apr26'
metadata_csv = '/path/to/data/project/hypersampling/alphagenome/metadata_ag.csv'
os.makedirs(output_dir, exist_ok=True)

target_file = 'snapatac_atac_ag_shift.h5ad'

# --- Library list ---
cell_anno = pd.read_csv(metadata_csv, index_col=0, low_memory=False)
libraries = pd.Series(cell_anno['combinedID'].unique())
print(f'Libraries: {len(libraries)}', flush=True)

# --- Get uns from first library ---
print('Loading uns from first library...', flush=True)
adata = ad.read_h5ad(f'{input_dir}/{libraries.iloc[0]}/{target_file}')
uns_dir = adata.uns.copy()
del adata
print(f'uns keys: {list(uns_dir.keys())}', flush=True)

# --- Concat ---
print(f'Running concat_on_disk for {len(libraries)} libraries...', flush=True)
h5ad_paths = [f'{input_dir}/{lib}/{target_file}' for lib in libraries]
out_path = f'{output_dir}/{target_file}'
ad.experimental.concat_on_disk(h5ad_paths, out_path)
print('concat_on_disk done', flush=True)

# --- Read back and add uns ---
print('Adding uns to merged file...', flush=True)
adata = ad.read_h5ad(out_path)
adata.uns = uns_dir
adata.write_h5ad(out_path)
print(f'Written: {out_path} ({adata.n_obs} cells)', flush=True)
del adata

print('\nALL DONE', flush=True)
