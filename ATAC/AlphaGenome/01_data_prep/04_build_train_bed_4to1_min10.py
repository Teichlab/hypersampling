#!/usr/bin/env python
"""
Construct the actually-used training BED:
    heart_allCS_fold0_train_fullGenome_upsampled4to1_with_min10_marker_peaks.bed

Construction (verified math, 97,080 rows = 41,694 + 3 × 18,462):
  - Start from ALL AlphaGenome fold-0 train intervals (n = 41,694)
  - Identify "min10 informative" = intervals overlapping >= 10 marker peaks
    across the 65 heart cell-state marker-peak set (n = 18,462)
  - Concatenate: [all_train_intervals] + 3 copies of [min10_informative]
  - This yields a 4x upsampling of informative intervals
    (1 baseline copy from all_train + 3 upsampled copies)
  - Shuffle with seed=42

Notes:
  - This is NOT a 10%-genome subsample. Two other variants exist for reference:
      heart_allCS_fold0_train_10pctGenome_upsampled_with_marker_peaks.bed
        (10% genome + 3x min1 informative; 117,725 rows; NOT used in training)
      heart_allCS_fold0_train_fullGenome_upsampled_with_marker_peaks.bed
        (full + 3x min1 informative; 155,250 rows; NOT used)
  - The actual training submitters (02_training/01_*.sh, 03_*.sh) reference
    this min10/4to1 variant.

Reproduces the file inferred from the wc + math verification done on
2026-05-26 against the CSD3-pulled BED. The original CSD3 generator was
likely an ad-hoc variant of 004_heart_all_cellstates.py with
`informative = marker_peak_count >= 10` (instead of >= 1).
"""
import os
import numpy as np
import pandas as pd

WORK_DIR = '/path/to/data/project/hypersampling/alphagenome/heart_ag'

# Input: per-train-interval marker peak counts produced by 04_all_cellstates.py
PEAK_STATS_CSV = f'{WORK_DIR}/heart_allCS_fold0_train_peak_stats.csv'

# Output
OUT_BED = f'{WORK_DIR}/heart_allCS_fold0_train_fullGenome_upsampled4to1_with_min10_marker_peaks.bed'

MIN_MARKER_PEAKS = 10
UPSAMPLE_FACTOR = 3       # 3 extra copies + 1 baseline = 4x total informative coverage
SEED = 42


def main() -> None:
    train_df = pd.read_csv(PEAK_STATS_CSV, index_col=0)
    n_full = len(train_df)
    informative = train_df.loc[
        train_df['marker_peak_count'] >= MIN_MARKER_PEAKS,
        ['Chromosome', 'Start', 'End', 'fold'],
    ]
    n_inf = len(informative)

    print(f'Full AG fold-0 train intervals: {n_full}', flush=True)
    print(f'Min{MIN_MARKER_PEAKS} informative intervals: {n_inf}', flush=True)
    print(f'Expected output rows: {n_full} + {UPSAMPLE_FACTOR}*{n_inf} '
          f'= {n_full + UPSAMPLE_FACTOR * n_inf}', flush=True)

    upsampled = pd.concat(
        [train_df[['Chromosome', 'Start', 'End', 'fold']]]
        + [informative] * UPSAMPLE_FACTOR,
        ignore_index=True,
    )

    np.random.seed(SEED)
    upsampled = upsampled.iloc[
        np.random.choice(len(upsampled), len(upsampled), replace=False)
    ].copy()

    os.makedirs(WORK_DIR, exist_ok=True)
    upsampled.to_csv(OUT_BED, header=None, index=False, sep='\t')
    print(f'\nWrote {OUT_BED}', flush=True)
    print(f'Actual rows: {len(upsampled)}', flush=True)


if __name__ == '__main__':
    main()
