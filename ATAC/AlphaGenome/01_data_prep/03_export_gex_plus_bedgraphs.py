"""
NOTE: This is NOT a standalone script in the original CSD3 source tree.
The gex_plus bedGraph export logic was INLINED inside the SLURM driver
shell script `gex_plus_5Apr26.sh` (PYEOF heredoc block).
Extracted here verbatim for code-review parity with the gex_minus path,
which DOES have a separate `export_gex_minus_bedgraphs_v3.py`.

Source: scripts/data_export_gex_plus_5Apr26.sh, Step 4 heredoc block
(/path/to/data/project/hypersampling/alphagenome/gex_plus_5Apr26.sh)
"""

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
    sp.ex.export_coverage(
        gex_plus_sub, groupby='cell_state_12Nov2024', bin_size=1, out_dir=OUTPUT_DIR,
        output_format='bedgraph', normalization=None, n_jobs=-1, max_frag_length=None,
        suffix='.bedGraph', prefix='gex_plus_HS.', tempdir=TMP_DIR,
    )
    print(f'  export done: {time.time()-t1:.1f}s', flush=True)
    del gex_plus_sub; gc.collect()

print('\nALL DONE', flush=True)
