#!/usr/bin/env python
"""
007 prep for ALL 65 cell states.
1. Convert all bedGraphs to bigWigs
2. Compute nonzero_mean for each track
3. Generate track_metadata and nonzero_means CSV
"""
import os
import subprocess
import numpy as np
import pandas as pd
import pyBigWig
import glob

WORK_DIR = '/path/to/data/project/hypersampling/alphagenome/heart_ag'
BEDGRAPH_DIR = '/path/to/data/project/hypersampling/alphagenome/bigwigs_lvl4_5Apr26'
BIGWIG_DIR = f'{WORK_DIR}/bigwigs_allCS'
CHROM_SIZES = '/path/to/data/resources/hg38.chrom.sizes'

os.makedirs(BIGWIG_DIR, exist_ok=True)

# Discover all cell states from bedGraph files
atac_bgs = sorted(glob.glob(f'{BEDGRAPH_DIR}/atac_HS.*.bedGraph'))
cell_states = [os.path.basename(f).replace('atac_HS.', '').replace('.bedGraph', '') for f in atac_bgs]
print(f'Cell states found: {len(cell_states)}', flush=True)

MODALITIES = {
    'atac': {'prefix': 'atac_HS', 'output_type': 'ATAC', 'strand': '.'},
    'gex_plus': {'prefix': 'gex_plus_HS', 'output_type': 'RNA_SEQ', 'strand': '+'},
    'gex_minus': {'prefix': 'gex_minus_HS', 'output_type': 'RNA_SEQ', 'strand': '-'},
}

# =====================================================================
# 1. Convert bedGraphs to bigWigs
# =====================================================================
print('\n=== Converting bedGraphs to bigWigs ===', flush=True)
converted = 0
skipped = 0
failed = 0

for state in cell_states:
    for mod_key, mod_info in MODALITIES.items():
        bg_file = f'{BEDGRAPH_DIR}/{mod_info["prefix"]}.{state}.bedGraph'
        bw_file = f'{BIGWIG_DIR}/{mod_info["prefix"]}.{state}.bw'

        if os.path.exists(bw_file):
            skipped += 1
            continue

        if not os.path.exists(bg_file):
            print(f'  WARNING: missing {bg_file}', flush=True)
            failed += 1
            continue

        sorted_bg = f'{bw_file}.sorted.tmp'
        try:
            subprocess.run(f'sort -k1,1 -k2,2n {bg_file} > {sorted_bg}',
                           shell=True, check=True)
            subprocess.run(['bedGraphToBigWig', sorted_bg, CHROM_SIZES, bw_file],
                           check=True, capture_output=True, text=True)
            converted += 1
        except subprocess.CalledProcessError as e:
            print(f'  ERROR: {state} {mod_key}: {e.stderr[:200] if e.stderr else ""}', flush=True)
            failed += 1
        finally:
            if os.path.exists(sorted_bg):
                os.remove(sorted_bg)

    if (cell_states.index(state) + 1) % 10 == 0:
        print(f'  Progress: {cell_states.index(state)+1}/{len(cell_states)} states', flush=True)

print(f'Converted: {converted}, Skipped: {skipped}, Failed: {failed}', flush=True)

# =====================================================================
# 2. Compute nonzero_mean + track_metadata
# =====================================================================
print('\n=== Computing nonzero_mean ===', flush=True)
track_rows = []
means_rows = []

for state in cell_states:
    for mod_key, mod_info in MODALITIES.items():
        bw_file = f'{BIGWIG_DIR}/{mod_info["prefix"]}.{state}.bw'
        if not os.path.exists(bw_file):
            continue

        bw = pyBigWig.open(bw_file)
        total_sum = 0.0
        total_nonzero = 0
        for chrom, length in bw.chroms().items():
            vals = bw.values(chrom, 0, length)
            arr = np.array(vals, dtype=np.float32)
            nonzero_mask = arr > 0
            total_sum += arr[nonzero_mask].sum()
            total_nonzero += nonzero_mask.sum()
        bw.close()

        nonzero_mean = total_sum / total_nonzero if total_nonzero > 0 else 0.0

        if mod_info['strand'] == '.':
            track_name = f'{state} {mod_info["output_type"]}'
        else:
            track_name = f'{state} {mod_info["output_type"]} {mod_info["strand"]}'

        track_rows.append({
            'output_type': mod_info['output_type'],
            'name': track_name,
            'strand': mod_info['strand'],
            'file_path': bw_file,
            'cell_type': state,
            'nonzero_mean': nonzero_mean,
        })

        bw_basename = os.path.splitext(os.path.basename(bw_file))[0]
        modality = 'atac' if mod_info['output_type'] == 'ATAC' else 'rna_seq'
        means_rows.append({
            'modality': modality,
            'track_name': bw_basename,
            'nonzero_mean': nonzero_mean,
        })

    if (cell_states.index(state) + 1) % 10 == 0:
        print(f'  Progress: {cell_states.index(state)+1}/{len(cell_states)} states', flush=True)

# Export
track_metadata = pd.DataFrame(track_rows)
track_metadata.to_csv(f'{WORK_DIR}/heart_allCS_track_metadata.csv')
print(f'\nTrack metadata: {len(track_metadata)} tracks', flush=True)

means_df = pd.DataFrame(means_rows)
means_df.to_csv(f'{WORK_DIR}/heart_allCS_track_nonzero_means.csv')
print(f'Nonzero means: {len(means_df)} tracks', flush=True)

print('\nALL DONE', flush=True)
