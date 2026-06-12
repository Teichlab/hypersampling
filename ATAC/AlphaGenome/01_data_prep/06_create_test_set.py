#!/usr/bin/env python
"""
006 equivalent for heart data.
Create test sets for evaluating fine-tuned AlphaGenome model.
Part A: Heart ATAC peaks in test fold, no train overlap within 1MB
Part B: Coding genes in test fold, with expression stats from heart pseudobulk
"""
import os
import numpy as np
import pandas as pd
import pyranges
import scanpy as sc

from alphagenome.data import fold_intervals
from alphagenome.models.dna_model import ModelVersion, Organism

# --- Paths ---
WORK_DIR = '/path/to/data/project/hypersampling/alphagenome/heart_ag'
PEAK_DIR = '/path/to/data/projects/hypersampling/data/ATAC'
ALL_PEAKS_BED = f'{PEAK_DIR}/all_peaks/all_peaks.bed'
ALL_PEAKS_CSV = f'{PEAK_DIR}/all_peaks/all_peaks.csv'
MARKER_PEAK_DIR = f'{PEAK_DIR}/marker_peaks/cell_state_12Nov2024/beds/FDR0.1_LFC0.5_rescue500'
GTF_PATH = '/path/to/data/resources/GRCh38_v32_filtered.gtf'
CHROM_SIZES = '/path/to/data/resources/hg38.chrom.sizes'
GEX_DIR = '/path/to/data/projects/hypersampling/data/GEX/objects'

os.makedirs(WORK_DIR, exist_ok=True)

# =====================================================================
# Get AG fold intervals
# =====================================================================
print('Getting AG fold intervals...', flush=True)
ORGANISM = Organism.HOMO_SAPIENS
MODEL_VERSION = ModelVersion.FOLD_0

ag_train_df = fold_intervals.get_fold_intervals(MODEL_VERSION, ORGANISM, fold_intervals.Subset.TRAIN).rename(
    columns={'chromosome': 'Chromosome', 'start': 'Start', 'end': 'End'})
ag_test_df = fold_intervals.get_fold_intervals(MODEL_VERSION, ORGANISM, fold_intervals.Subset.TEST).rename(
    columns={'chromosome': 'Chromosome', 'start': 'Start', 'end': 'End'})

ag_train_pr = pyranges.PyRanges(ag_train_df)
ag_test_pr = pyranges.PyRanges(ag_test_df)

chrom_sizes = pd.read_csv(CHROM_SIZES, sep='\t', header=None, names=['Chromosome', 'Length'])

# =====================================================================
# Part A: ATAC peaks test set
# =====================================================================
print('\n=== Part A: ATAC peak test set ===', flush=True)

# Load all peaks with metadata
all_peaks = pd.read_csv(ALL_PEAKS_CSV, index_col=0)
all_peaks = all_peaks.rename(columns={'seqnames': 'Chromosome', 'start': 'Start', 'end': 'End'})
all_peaks['Name'] = all_peaks.index
print(f'  All peaks: {len(all_peaks)}', flush=True)

# Assign peaks to AG fold
all_peaks_pr = pyranges.PyRanges(all_peaks[['Chromosome', 'Start', 'End', 'Name']])
test_overlap = ag_test_pr.join(all_peaks_pr, suffix="_peak").df
# Name column from peaks (no suffix since only peaks have 'Name')
peak_name_col = 'Name_peak' if 'Name_peak' in test_overlap.columns else 'Name'
test_peaks = all_peaks[all_peaks['Name'].isin(test_overlap[peak_name_col].unique())].copy()
print(f'  Peaks in test fold: {len(test_peaks)}', flush=True)

# Remove peaks within 1MB of training set
test_peaks_extended = pyranges.PyRanges(test_peaks[['Chromosome', 'Start', 'End', 'Name']]).extend(524288)
train_overlap = ag_train_pr.join(test_peaks_extended, suffix="_ref").df
peak_ref_col = 'Name_ref' if 'Name_ref' in train_overlap.columns else 'Name'
peaks_too_close = train_overlap[peak_ref_col].unique()
test_peaks_conf = test_peaks[~test_peaks['Name'].isin(peaks_too_close)].copy()
print(f'  After removing train-proximal: {len(test_peaks_conf)}', flush=True)

# Remove peaks extending beyond chromosome bounds
test_peaks_conf = test_peaks_conf[(test_peaks_conf['Start'] - 524288) > 0].copy()
to_exclude = []
for i in range(test_peaks_conf.shape[0]):
    chrom = test_peaks_conf.iloc[i]['Chromosome']
    end = test_peaks_conf.iloc[i]['End']
    chrom_len = chrom_sizes.loc[chrom_sizes['Chromosome'] == chrom, 'Length']
    if len(chrom_len) > 0 and (end + 524288) > chrom_len.values[0]:
        to_exclude.append(test_peaks_conf.iloc[i]['Name'])
test_peaks_conf = test_peaks_conf[~test_peaks_conf['Name'].isin(to_exclude)].reset_index(drop=True)
print(f'  After chromosome boundary check: {len(test_peaks_conf)}', flush=True)

# Export
test_peaks_conf.to_csv(f'{WORK_DIR}/heart_peaks_in_fold0_test.csv')
test_peaks_conf[['Chromosome', 'Start', 'End', 'Name']].to_csv(
    f'{WORK_DIR}/heart_peaks_in_fold0_test.bed', sep='\t', index=False, header=False)

# 10% subsample for quick evaluation
np.random.seed(42)
n_sub = max(int(len(test_peaks_conf) * 0.1), 100)
sub_idx = np.random.choice(test_peaks_conf.index, min(n_sub, len(test_peaks_conf)), replace=False)
test_peaks_sub = test_peaks_conf.loc[sub_idx]
test_peaks_sub[['Chromosome', 'Start', 'End', 'Name']].to_csv(
    f'{WORK_DIR}/heart_peaks_in_fold0_test_subsampled10perc.bed', sep='\t', index=False, header=False)
print(f'  10% subsample: {len(test_peaks_sub)}', flush=True)

# =====================================================================
# Part B: Coding genes test set
# =====================================================================
print('\n=== Part B: Coding genes test set ===', flush=True)

genes_gtf = pyranges.read_gtf(GTF_PATH)
coding_genes = genes_gtf[(genes_gtf.df['Feature'] == 'gene') & (genes_gtf.df['gene_type'] == 'protein_coding')]
print(f'  Protein-coding genes: {len(coding_genes)}', flush=True)

# Genes in test set
test_gene_overlap = coding_genes.join(ag_test_pr, suffix="_ref").df
coding_genes_test = coding_genes[coding_genes.df['gene_id'].isin(test_gene_overlap['gene_id'])]

# Extend to 1MB and exclude train-proximal
MIN_SIZE = 1048576
df_ext = coding_genes_test.df.copy()
lengths = df_ext['End'] - df_ext['Start']
short_mask = lengths < MIN_SIZE
deficit = MIN_SIZE - lengths[short_mask]
df_ext.loc[short_mask, 'Start'] = (df_ext.loc[short_mask, 'Start'] - deficit // 2).clip(lower=0).astype(int)
df_ext.loc[short_mask, 'End'] = (df_ext.loc[short_mask, 'End'] + (deficit - deficit // 2)).astype(int)
coding_genes_test_ext = pyranges.PyRanges(df_ext)

train_gene_overlap = coding_genes_test_ext.join(ag_train_pr, suffix="_ref").df
coding_genes_test = coding_genes_test[~coding_genes_test.df['gene_id'].isin(train_gene_overlap['gene_id'])]

# Chromosome boundary check + size filter
cg_df = coding_genes_test.df[['Chromosome', 'Start', 'End', 'gene_name', 'Score', 'Strand', 'gene_id']].copy()
cg_df = cg_df[(cg_df['Start'] - 524288) > 0].reset_index(drop=True)
to_exclude = []
for i in range(cg_df.shape[0]):
    chrom = cg_df.iloc[i]['Chromosome']
    end = cg_df.iloc[i]['End']
    chrom_len = chrom_sizes.loc[chrom_sizes['Chromosome'] == chrom, 'Length']
    if len(chrom_len) > 0 and (end + 524288) > chrom_len.values[0]:
        to_exclude.append(i)
cg_df = cg_df.drop(to_exclude).reset_index(drop=True)
cg_df = cg_df[(cg_df['End'] - cg_df['Start']) < 524288].reset_index(drop=True)
print(f'  Test coding genes after filtering: {len(cg_df)}', flush=True)

# Expression stats from heart GEX (global object)
# Copy to Lustre first to avoid NFS I/O issues
RDS_GEX = '/rds/user/user/hpc-work/hypersampling/alphagenome/h5ad/global_gex.h5ad'
SRC_GEX = f'{GEX_DIR}/hypersampling_cell_state_annotated_12Nov2024___global.h5ad'
os.makedirs(os.path.dirname(RDS_GEX), exist_ok=True)
if not os.path.exists(RDS_GEX):
    import shutil
    print('  Copying global h5ad to Lustre...', flush=True)
    shutil.copy2(SRC_GEX, RDS_GEX)
    print('  Copy done', flush=True)
print('  Loading heart GEX (backed mode)...', flush=True)
gex = sc.read_h5ad(RDS_GEX, backed='r')
print(f'  Shape: {gex.shape}', flush=True)

# Get gene names
if 'gene_name' in gex.var.columns:
    gene_names = gex.var['gene_name'].astype(str).values
else:
    gene_names = gex.var_names.values
n_genes = len(gene_names)
n_cells = gex.n_obs

# Compute per-cell total counts for CPM normalization, then gene stats in chunks
print('  Computing gene expression stats in chunks...', flush=True)
CHUNK_SIZE = 10000
gene_max_cpm = np.zeros(n_genes, dtype=np.float64)
gene_sum = np.zeros(n_genes, dtype=np.float64)
gene_sumsq = np.zeros(n_genes, dtype=np.float64)
gene_nonzero = np.zeros(n_genes, dtype=np.int64)

# First pass: get per-cell total counts
cell_totals = np.zeros(n_cells, dtype=np.float64)
for start in range(0, n_cells, CHUNK_SIZE):
    end = min(start + CHUNK_SIZE, n_cells)
    chunk = gex.X[start:end]
    if hasattr(chunk, 'toarray'):
        chunk = chunk.toarray()
    cell_totals[start:end] = chunk.sum(axis=1)
    if start % 100000 == 0:
        print(f'    cell totals: {start}/{n_cells}', flush=True)

# Second pass: compute CPM-normalized stats
for start in range(0, n_cells, CHUNK_SIZE):
    end = min(start + CHUNK_SIZE, n_cells)
    chunk = gex.X[start:end]
    if hasattr(chunk, 'toarray'):
        chunk = chunk.toarray().astype(np.float64)
    # CPM normalize
    totals = cell_totals[start:end, np.newaxis]
    totals[totals == 0] = 1
    chunk_cpm = chunk / totals * 1e6
    # Update stats
    gene_max_cpm = np.maximum(gene_max_cpm, chunk_cpm.max(axis=0))
    gene_sum += chunk_cpm.sum(axis=0)
    gene_sumsq += (chunk_cpm ** 2).sum(axis=0)
    gene_nonzero += (chunk_cpm > 0).sum(axis=0)
    if start % 100000 == 0:
        print(f'    gene stats: {start}/{n_cells}', flush=True)

gex.file.close()

# Gini index from CPM means per cell_state would be ideal but expensive
# Approximate with coefficient of variation as proxy for cell-type specificity
gene_mean = gene_sum / n_cells
gene_var = gene_sumsq / n_cells - gene_mean ** 2
gene_cv = np.sqrt(np.maximum(gene_var, 0)) / np.maximum(gene_mean, 1e-10)

def calculate_gini(array):
    array = array.flatten().clip(0, None) + 0.0000001
    array = np.sort(array)
    index = np.arange(1, array.size + 1)
    return (np.sum((2 * index - array.size - 1) * array)) / (array.size * np.sum(array))

# Use max CPM as expression threshold, CV as specificity proxy
expr_stats = pd.DataFrame({
    'gene_name': gene_names,
    'CPM': gene_max_cpm,
    'Gini_index': gene_cv,  # CV as proxy for Gini
})
print(f'  Genes with CPM >= 10: {(expr_stats["CPM"] >= 10).sum()}', flush=True)

# Merge with test genes
cg_df = pd.merge(cg_df, expr_stats, on='gene_name', how='left')
print(f'  Genes with CPM >= 10: {(cg_df["CPM"] >= 10).sum()}', flush=True)
print(f'  Genes with CPM >= 10 & Gini >= 0.5: {((cg_df["CPM"] >= 10) & (cg_df["Gini_index"] >= 0.5)).sum()}', flush=True)

# Export
cg_df.to_csv(f'{WORK_DIR}/heart_coding_genes_in_fold0_test_stats.csv')
cg_df[['Chromosome', 'Start', 'End', 'gene_name', 'Score', 'Strand', 'gene_id']].to_csv(
    f'{WORK_DIR}/heart_coding_genes_in_fold0_test.bed', sep='\t', index=False, header=False)

cg_df[cg_df['CPM'] >= 10][['Chromosome', 'Start', 'End', 'gene_name', 'Score', 'Strand', 'gene_id']].to_csv(
    f'{WORK_DIR}/heart_coding_genes_in_fold0_test_min10cpm.bed', sep='\t', index=False, header=False)

cg_df[(cg_df['CPM'] >= 10) & (cg_df['Gini_index'] >= 0.5)][['Chromosome', 'Start', 'End', 'gene_name', 'Score', 'Strand', 'gene_id']].to_csv(
    f'{WORK_DIR}/heart_coding_genes_in_fold0_test_min10cpm_min0.5Gini.bed', sep='\t', index=False, header=False)

del gex
print('\nALL DONE', flush=True)
