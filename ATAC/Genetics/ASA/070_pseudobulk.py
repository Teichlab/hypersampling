#!/usr/bin/env python3
"""070: Pseudobulk aggregation by analysis level."""

import os
import numpy as np
import pandas as pd

from pipeline_config import (CFG, load_metadata, get_level_groups,
                              results_path, print_header, print_done)


def main():
    print_header("070: Pseudobulk")
    COUNTS_PATH = os.path.join(results_path("allele_counts"), "allele_counts_per_barcode.tsv.gz")
    counts = pd.read_csv(COUNTS_PATH, sep="\t", compression="gzip")
    metadata, donors, levels = load_metadata()
    print(f"Barcode counts: {len(counts):,}")
    print(f"Unique barcodes in counts: {counts['barcode'].nunique():,}")
    print(f"Unique barcodes in cells.csv: {metadata['barcode'].nunique():,}")

    # ── Merge metadata onto counts ───────────────────────────────────────────
    # cells.csv is the single source of truth for barcode → donor and level
    # assignments. Merge on barcode only; the donor column from counts (which
    # comes from BAM filenames) is kept for validation but metadata's
    # assignments are authoritative for level columns.
    #
    # Deduplicate metadata by barcode first to prevent row inflation.
    meta_dedup = metadata.drop_duplicates(subset=["barcode"], keep="first")

    # Identify level columns (everything in metadata except barcode and donor)
    level_cols = [c for c in meta_dedup.columns if c not in ("barcode", "donor")]

    # Only merge the level columns (+ metadata donor for cross-check)
    meta_for_merge = meta_dedup[["barcode"] + level_cols].copy()

    n_before = len(counts)
    counts = counts.merge(meta_for_merge, on="barcode", how="left")
    n_after = len(counts)

    if n_after != n_before:
        print(f"  WARNING: merge changed row count {n_before:,} → {n_after:,} "
              f"(this should not happen with deduplicated metadata)")

    # Report overlap
    bc_counts = set(counts["barcode"].unique())
    bc_meta = set(meta_dedup["barcode"].unique())
    overlap = bc_counts & bc_meta
    only_counts = bc_counts - bc_meta
    only_meta = bc_meta - bc_counts
    print(f"Barcode overlap: {len(overlap):,} shared, "
          f"{len(only_counts):,} in counts only, "
          f"{len(only_meta):,} in cells.csv only")

    # How many count rows got level annotations?
    if level_cols:
        n_annotated = counts[level_cols[0]].notna().sum()
        print(f"Annotated with level info: {n_annotated:,}/{len(counts):,}")

    for level in levels:
        OUT = results_path("pseudobulk", level)
        groups = get_level_groups(metadata, level)

        if level == "bulk":
            # Aggregate per donor × SNP × modality
            for mod_set, suffix in [
                (["gex", "atac"], "by_modality"),
                (None, "combined"),
            ]:
                if mod_set:
                    sub = counts[counts["modality"].isin(mod_set)]
                    pb = (sub.groupby(["donor", "snp_id", "chr", "pos", "modality"])
                          .agg(ref_count=("ref_count", "sum"), alt_count=("alt_count", "sum"),
                               n_barcodes=("barcode", "nunique")).reset_index())
                else:
                    pb = (counts.groupby(["donor", "snp_id", "chr", "pos"])
                          .agg(ref_count=("ref_count", "sum"), alt_count=("alt_count", "sum"),
                               n_barcodes=("barcode", "nunique")).reset_index())
                    pb["modality"] = "combined"

                pb["total"] = pb["ref_count"] + pb["alt_count"]
                pb["alt_frac"] = pb["alt_count"] / pb["total"]

                if suffix == "by_modality":
                    mod_pb = pb
                else:
                    bulk_pb = pd.concat([mod_pb, pb], ignore_index=True)

            bulk_pb.to_csv(os.path.join(OUT, "pseudobulk.tsv.gz"),
                            sep="\t", index=False, compression="gzip")
            print(f"  bulk: {len(bulk_pb):,} rows, "
                  f"{bulk_pb['donor'].nunique()} donors, "
                  f"{bulk_pb['snp_id'].nunique()} SNPs")

        else:
            matched = counts[counts[level].notna()]
            if len(matched) == 0:
                print(f"  {level}: no annotated barcodes, skipping")
                continue

            # Per-modality
            pb_mod = (matched.groupby(["donor", level, "snp_id", "chr", "pos", "modality"])
                      .agg(ref_count=("ref_count", "sum"), alt_count=("alt_count", "sum"),
                           n_barcodes=("barcode", "nunique")).reset_index())
            # Combined
            pb_comb = (matched.groupby(["donor", level, "snp_id", "chr", "pos"])
                       .agg(ref_count=("ref_count", "sum"), alt_count=("alt_count", "sum"),
                            n_barcodes=("barcode", "nunique")).reset_index())
            pb_comb["modality"] = "combined"

            pb = pd.concat([pb_mod, pb_comb], ignore_index=True)
            pb["total"] = pb["ref_count"] + pb["alt_count"]
            pb["alt_frac"] = pb["alt_count"] / pb["total"]

            pb.to_csv(os.path.join(OUT, "pseudobulk.tsv.gz"),
                       sep="\t", index=False, compression="gzip")

            # Coverage summary
            comb = pb[pb["modality"] == "combined"]
            cov = []
            for g in groups:
                sub = comb[comb[level] == g]
                cov.append({"group": g, "n_donors": sub["donor"].nunique(),
                            "n_pairs_gte10": (sub["total"] >= 10).sum(),
                            "median_reads": sub["total"].median()})
            cov_df = pd.DataFrame(cov)
            cov_df.to_csv(os.path.join(OUT, "coverage.tsv"), sep="\t", index=False)
            print(f"  {level}: {len(pb):,} rows, {len(groups)} groups")

    print_done("070: Pseudobulk", results_path("pseudobulk"))


if __name__ == "__main__":
    main()
