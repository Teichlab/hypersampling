#!/usr/bin/env python
"""
Recompute per-track nonzero_mean for the scaled allCS bigWig set
and emit (a) updated metadata CSV (preserves the original schema) and
(b) precomputed track-means CSV in the format expected by
alphagenome_torch_finetune.py's load_precomputed_track_means().

Inputs:
  --metadata     existing heart_allCS_track_metadata.csv (raw-coverage version)
  --scaled-dir   directory containing the scaled .bw files (basename match)
Outputs:
  --out-metadata heart_allCS_track_metadata_scaled.csv
  --out-means    heart_allCS_track_nonzero_means_scaled.csv
                 columns: modality,track_name,nonzero_mean
"""
import argparse
import os
import sys
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import pandas as pd
import pyBigWig

CHROMS_OF_INTEREST = [f"chr{i}" for i in range(1, 23)] + ["chrX", "chrY"]


def compute_nonzero_mean(bw_path: str) -> float:
    """Length-weighted mean over non-zero intervals across autosomes + chrX/Y."""
    bw = pyBigWig.open(bw_path)
    try:
        chroms = bw.chroms()
        total_sum = 0.0
        total_len = 0
        for chrom in CHROMS_OF_INTEREST:
            if chrom not in chroms:
                continue
            ivs = bw.intervals(chrom) or []
            for start, end, val in ivs:
                if val == 0:
                    continue
                length = end - start
                total_sum += float(val) * length
                total_len += length
        return (total_sum / total_len) if total_len > 0 else 0.0
    finally:
        bw.close()


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--metadata", required=True)
    ap.add_argument("--scaled-dir", required=True)
    ap.add_argument("--out-metadata", required=True)
    ap.add_argument("--out-means", required=True)
    ap.add_argument("--workers", type=int, default=16)
    args = ap.parse_args()

    md = pd.read_csv(args.metadata, index_col=0)
    print(f"Loaded {len(md)} tracks from {args.metadata}", flush=True)

    md["file_path_scaled"] = md["file_path"].apply(
        lambda p: os.path.join(args.scaled_dir, os.path.basename(p))
    )

    missing = [p for p in md["file_path_scaled"] if not os.path.exists(p)]
    if missing:
        print(f"ERROR: {len(missing)} scaled bigWig files missing.", file=sys.stderr)
        for p in missing[:10]:
            print(f"  {p}", file=sys.stderr)
        return 1

    print(
        f"Computing nonzero_mean for {len(md)} tracks "
        f"with {args.workers} workers...",
        flush=True,
    )
    means: dict[str, float] = {}
    with ProcessPoolExecutor(max_workers=args.workers) as exe:
        futures = {
            exe.submit(compute_nonzero_mean, p): p for p in md["file_path_scaled"]
        }
        done = 0
        for fut in as_completed(futures):
            p = futures[fut]
            try:
                means[p] = fut.result()
            except Exception as e:
                print(f"FAIL {p}: {e}", file=sys.stderr)
                means[p] = float("nan")
            done += 1
            if done % 10 == 0 or done == len(md):
                print(f"  {done}/{len(md)}", flush=True)

    md["nonzero_mean_new"] = md["file_path_scaled"].map(means)

    if md["nonzero_mean_new"].isna().any():
        print(
            f"ERROR: {int(md['nonzero_mean_new'].isna().sum())} tracks failed.",
            file=sys.stderr,
        )
        return 1

    # Updated metadata: replace file_path + nonzero_mean, keep schema
    md_out = md.copy()
    md_out["file_path"] = md_out["file_path_scaled"]
    md_out["nonzero_mean"] = md_out["nonzero_mean_new"]
    md_out = md_out.drop(columns=["file_path_scaled", "nonzero_mean_new"])
    md_out.to_csv(args.out_metadata)
    print(f"Wrote {args.out_metadata}", flush=True)

    # Precomputed means in finetune.py format
    modality_map = {"ATAC": "atac", "RNA_SEQ": "rna_seq"}
    means_df = pd.DataFrame(
        {
            "modality": md_out["output_type"].map(modality_map),
            "track_name": md_out["file_path"].apply(lambda p: Path(p).stem),
            "nonzero_mean": md_out["nonzero_mean"],
        }
    )
    if means_df["modality"].isna().any():
        bad = md_out[means_df["modality"].isna()]["output_type"].unique()
        print(f"ERROR: unknown output_type values: {bad}", file=sys.stderr)
        return 1

    means_df.to_csv(args.out_means, index=False)
    print(f"Wrote {args.out_means}", flush=True)
    print(means_df.head().to_string(), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
