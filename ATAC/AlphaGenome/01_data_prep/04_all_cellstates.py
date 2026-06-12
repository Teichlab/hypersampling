#!/usr/bin/env python
"""
004 for all cell states: count marker peaks per AG fold interval.
Report informative region counts at various thresholds.
"""
import os, glob
import numpy as np
import pandas as pd
import pyranges
from alphagenome.models.dna_model import ModelVersion, Organism
from alphagenome.data import fold_intervals

WORK_DIR = '/path/to/data/project/hypersampling/alphagenome/heart_ag'
MARKER_PEAK_DIR = '/path/to/data/projects/hypersampling/data/ATAC/marker_peaks/cell_state_12Nov2024/beds/FDR0.1_LFC0.5_rescue500'

os.makedirs(WORK_DIR, exist_ok=True)

# --- Load ALL marker peaks ---
print('Loading all marker peaks...', flush=True)
bed_files = sorted(glob.glob(f'{MARKER_PEAK_DIR}/*_marker_peaks.bed'))
all_markers = []
for bf in bed_files:
    mp = pd.read_csv(bf, header=None, sep='\t', names=['Chromosome', 'Start', 'End', 'Name', 'Log2FC'])
    state = os.path.basename(bf).replace('_marker_peaks.bed', '')
    mp['cell_state'] = state
    all_markers.append(mp)
    print(f'  {state}: {len(mp)} peaks', flush=True)

all_markers = pd.concat(all_markers, ignore_index=True)
print(f'Total marker peak entries: {len(all_markers)}', flush=True)
print(f'Cell states: {all_markers["cell_state"].nunique()}', flush=True)

marker_unique = all_markers.drop_duplicates(subset=['Chromosome', 'Start', 'End'])
print(f'Unique marker peak regions: {len(marker_unique)}', flush=True)

# --- AG fold intervals ---
print('\nGetting AG fold intervals...', flush=True)
train_df = fold_intervals.get_fold_intervals(ModelVersion.FOLD_0, Organism.HOMO_SAPIENS, fold_intervals.Subset.TRAIN).rename(
    columns={'chromosome': 'Chromosome', 'start': 'Start', 'end': 'End'})
train_df['Name'] = train_df['Chromosome'] + ':' + train_df['Start'].astype(str) + '-' + train_df['End'].astype(str)

valid_df = fold_intervals.get_fold_intervals(ModelVersion.FOLD_0, Organism.HOMO_SAPIENS, fold_intervals.Subset.VALID).rename(
    columns={'chromosome': 'Chromosome', 'start': 'Start', 'end': 'End'})
valid_df['Name'] = valid_df['Chromosome'] + ':' + valid_df['Start'].astype(str) + '-' + valid_df['End'].astype(str)

print(f'Train: {len(train_df)}, Valid: {len(valid_df)}', flush=True)

# --- Count marker peaks per interval ---
print('Counting marker peaks per interval...', flush=True)
train_pr = pyranges.PyRanges(train_df)
valid_pr = pyranges.PyRanges(valid_df)
marker_pr = pyranges.PyRanges(marker_unique[['Chromosome', 'Start', 'End', 'Name']])

for label, df, pr in [('train', train_df, train_pr), ('valid', valid_df, valid_pr)]:
    overlap = pr.join(marker_pr, suffix='_peak').df
    name_col = 'Name_peak' if 'Name_peak' in overlap.columns else 'Name'
    counts = overlap.value_counts('Name').reset_index().rename(columns={'count': 'marker_peak_count'})
    df_merged = pd.merge(df, counts, on='Name', how='left').fillna(0)
    if label == 'train':
        train_df = df_merged
    else:
        valid_df = df_merged

print('\n=== Informative region counts ===', flush=True)
for t in [1, 3, 5, 10, 20]:
    n_train = (train_df['marker_peak_count'] >= t).sum()
    n_valid = (valid_df['marker_peak_count'] >= t).sum()
    print(f'  >= {t}: train={n_train}, valid={n_valid}', flush=True)

# --- Export BED files ---
print('\nExporting BED files...', flush=True)
for threshold in [1, 5, 10]:
    for label, df in [('train', train_df), ('valid', valid_df)]:
        subset = df.loc[df['marker_peak_count'] >= threshold, ['Chromosome', 'Start', 'End', 'fold']]
        out = f'{WORK_DIR}/heart_allCS_fold0_{label}_min{threshold}_marker_peaks.bed'
        subset.to_csv(out, header=None, index=False, sep='\t')
        print(f'  {label} min{threshold}: {len(subset)}', flush=True)

# --- Upsampling options ---
informative = train_df[train_df['marker_peak_count'] >= 1]
n_full = len(train_df)
n_inf = len(informative)

print(f'\n=== Upsampling options ===', flush=True)
print(f'Full genome: {n_full}', flush=True)
print(f'Informative (>=1): {n_inf}', flush=True)
print(f'Option A: full + 3x inf = {n_full + 3*n_inf}', flush=True)
print(f'Option B: 10% genome + 3x inf = {int(n_full*0.1) + 3*n_inf}', flush=True)
print(f'Option C: 25% genome + 3x inf = {int(n_full*0.25) + 3*n_inf}', flush=True)
print(f'Option D: inf only x4 = {4*n_inf}', flush=True)


np.random.seed(42)

# Create Option A dataset
upsampled_full = pd.concat([
    train_df[['Chromosome', 'Start', 'End', 'fold']],
    informative[['Chromosome', 'Start', 'End', 'fold']],
    informative[['Chromosome', 'Start', 'End', 'fold']],
    informative[['Chromosome', 'Start', 'End', 'fold']],
]).reset_index(drop=True)
upsampled_full = upsampled_full.iloc[np.random.choice(len(upsampled_full), len(upsampled_full), replace=False)].copy()
upsampled_full.to_csv(f'{WORK_DIR}/heart_allCS_fold0_train_fullGenome_upsampled_with_marker_peaks.bed',
                      header=None, index=False, sep='\t')
print(f'Option A exported: {len(upsampled_full)} regions', flush=True)

# Stats export
train_df.to_csv(f'{WORK_DIR}/heart_allCS_fold0_train_peak_stats.csv')

print('\nALL DONE', flush=True)
