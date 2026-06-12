#!/usr/bin/env python3
"""
060: Per-barcode allele counting at SNP positions.

Uses original BAMs (which retain CB tags) but filters to only WASP-passed
reads. This is necessary because WASP remapping (STAR/bwa) strips CB tags,
so the WASP-filtered BAMs cannot be used directly for per-barcode counting.

GEX counting is UMI-deduplicated: reads sharing the same cell barcode (CB)
and UMI (UB) at a given SNP are collapsed into a single allele call via
majority vote. ATAC counting remains read-level (no UMI tags expected).

Outputs:
  - allele_counts_per_barcode.tsv.gz
  - allele_counts_bulk.tsv
"""

import os
import re
import time
import numpy as np
import pandas as pd
import pysam
from collections import defaultdict, Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing

from pipeline_config import (CFG, load_metadata, get_donors, bam_path,
                              wasp_bam_path, results_path,
                              print_header, print_done)

# 10x UMI barcodes are nucleotide strings, typically 10–12 bp.
# We validate the tag value to catch malformed BAMs early.
_UB_PATTERN = re.compile(r"^[ACGTN]{4,30}$")


def _validate_ub_tag(bam_path, modality, n_check=1000):
    """
    Validate that GEX BAM reads carry a well-formed UB (UMI) tag.

    Scans up to `n_check` reads that also have a CB tag.  Raises
    AssertionError if the tag is missing or malformed, which would
    silently produce incorrect (read-level) counts downstream.

    Skipped for ATAC BAMs where UMIs are not expected.
    """
    if modality != "gex":
        return

    bam = pysam.AlignmentFile(bam_path, "rb")
    n_seen = 0
    n_with_cb = 0
    n_with_ub = 0
    n_valid_ub = 0
    bad_examples = []

    for read in bam:
        n_seen += 1
        if n_seen > n_check:
            break
        if not read.has_tag("CB"):
            continue
        n_with_cb += 1
        if read.has_tag("UB"):
            n_with_ub += 1
            ub = read.get_tag("UB")
            if isinstance(ub, str) and _UB_PATTERN.match(ub):
                n_valid_ub += 1
            elif len(bad_examples) < 3:
                bad_examples.append(repr(ub))
    bam.close()

    # Must have found CB-tagged reads to evaluate
    assert n_with_cb > 0, (
        f"GEX BAM {bam_path}: no reads with CB tag found in first "
        f"{n_check} reads — cannot count per-barcode alleles"
    )

    # Every CB-tagged read must also carry UB
    ub_frac = n_with_ub / n_with_cb if n_with_cb else 0
    assert ub_frac > 0.95, (
        f"GEX BAM {bam_path}: only {n_with_ub}/{n_with_cb} CB-tagged reads "
        f"have a UB tag ({ub_frac:.1%}). UMI deduplication requires UB tags "
        f"on GEX reads. Check that the BAM was produced by Cell Ranger or "
        f"an equivalent pipeline that writes UB tags."
    )

    # UB values must look like nucleotide barcodes
    valid_frac = n_valid_ub / n_with_ub if n_with_ub else 0
    assert valid_frac > 0.95, (
        f"GEX BAM {bam_path}: {n_with_ub - n_valid_ub}/{n_with_ub} UB tags "
        f"are malformed (expected 4-30 nt string matching [ACGTN]+). "
        f"Examples: {', '.join(bad_examples)}"
    )


def _get_wasp_read_names(wasp_bam, snp_records):
    """
    Collect read names from the WASP-filtered BAM at SNP positions.

    These are the reads that survived WASP filtering. We use this set
    to filter the original BAM (which still has CB tags).
    """
    names = set()
    if not os.path.exists(wasp_bam):
        return names
    bam = pysam.AlignmentFile(wasp_bam, "rb")
    for chrom, pos_0, _, _, _, _ in snp_records:
        try:
            for read in bam.fetch(chrom, pos_0, pos_0 + 1):
                name = read.query_name
                # WASP ATAC processing appends /1 or /2 — strip for matching
                if name.endswith("/1") or name.endswith("/2"):
                    name = name[:-2]
                names.add(name)
        except ValueError:
            pass
    bam.close()
    return names


def count_alleles_per_barcode(orig_bam, wasp_bam, snp_records, donor, modality):
    """
    Count ref/alt alleles per cell barcode at each SNP.

    Reads the original BAM (which has CB tags) but only counts reads
    whose names appear in the WASP-filtered BAM.

    For GEX: counts are UMI-deduplicated. Reads sharing the same
    (barcode, UMI) at a SNP are collapsed via majority vote into a
    single ref or alt call. Ties are discarded.

    For ATAC: counts are read-level (no UMI deduplication).
    """
    results = []
    if not os.path.exists(orig_bam):
        return results
    if not os.path.exists(orig_bam + ".bai"):
        pysam.index(orig_bam)

    # Validate UB tags for GEX before proceeding
    _validate_ub_tag(orig_bam, modality)

    use_umi = (modality == "gex")

    # Build set of WASP-passed read names
    wasp_names = _get_wasp_read_names(wasp_bam, snp_records)
    use_wasp = len(wasp_names) > 0

    bam = pysam.AlignmentFile(orig_bam, "rb")
    for chrom, pos_0, pos_1, snp_id, ref, alt in snp_records:
        # For ATAC: direct per-barcode ref/alt counts
        barcode_counts = defaultdict(lambda: [0, 0])
        # For GEX: collect allele votes per (barcode, UMI), resolve after
        umi_votes = defaultdict(Counter)  # {(bc, umi): Counter({ref: n, alt: n})}

        try:
            for col in bam.pileup(chrom, pos_0, pos_0 + 1, truncate=True,
                                   min_base_quality=20, min_mapping_quality=20):
                if col.pos != pos_0:
                    continue
                for r in col.pileups:
                    if r.is_del or r.is_refskip or r.query_position is None:
                        continue
                    # Skip reads rejected by WASP
                    if use_wasp and r.alignment.query_name not in wasp_names:
                        continue
                    # Get cell barcode
                    if not r.alignment.has_tag("CB"):
                        continue
                    bc = r.alignment.get_tag("CB")
                    base = r.alignment.query_sequence[r.query_position].upper()

                    if base not in (ref, alt):
                        continue

                    if use_umi:
                        # GEX: accumulate votes per UMI
                        if not r.alignment.has_tag("UB"):
                            continue
                        umi = r.alignment.get_tag("UB")
                        umi_votes[(bc, umi)][base] += 1
                    else:
                        # ATAC: count reads directly
                        if base == ref:
                            barcode_counts[bc][0] += 1
                        else:
                            barcode_counts[bc][1] += 1
        except ValueError:
            continue

        # Resolve UMI votes into one allele call per molecule
        if use_umi:
            for (bc, umi), votes in umi_votes.items():
                ref_votes = votes.get(ref, 0)
                alt_votes = votes.get(alt, 0)
                # Majority vote; skip ties (ambiguous molecule)
                if ref_votes > alt_votes:
                    barcode_counts[bc][0] += 1
                elif alt_votes > ref_votes:
                    barcode_counts[bc][1] += 1
                # else: tie — discard this UMI (no allele call)

        for bc, (rc, ac) in barcode_counts.items():
            if rc + ac > 0:
                results.append({
                    "barcode": bc, "donor": donor, "modality": modality,
                    "snp_id": snp_id, "chr": chrom, "pos": pos_1,
                    "ref_count": rc, "alt_count": ac,
                })
    bam.close()
    return results


def _worker(args):
    """Wrapper for parallel execution."""
    orig_bam, wasp_bam, snp_records, donor, modality = args
    return donor, modality, count_alleles_per_barcode(
        orig_bam, wasp_bam, snp_records, donor, modality)


def main():
    print_header("060: Allele Counting")
    OUT = results_path("allele_counts")

    snps = pd.read_csv(os.path.join(results_path("genotype"), "snp_master.tsv"), sep="\t")
    donors = get_donors()
    metadata, _, _ = load_metadata()
    print(f"SNPs: {len(snps)}, Donors: {len(donors)}")

    # Prepare SNP records: (chr, pos_0based, pos_1based, snp_id, ref, alt)
    snp_records = []
    skipped = 0
    for _, r in snps.iterrows():
        if pd.notna(r["ref"]) and pd.notna(r["alt"]):
            snp_records.append((r["chr"], r["pos"] - 1, r["pos"],
                                r["snp_id"], r["ref"], r["alt"]))
        else:
            skipped += 1
    print(f"SNPs with ref+alt: {len(snp_records)}")
    if skipped:
        print(f"  Skipped {skipped} SNPs missing ref or alt allele")

    # Build job list: one per donor × modality
    # Use original BAMs (with CB tags) + WASP BAMs (for read name filtering)
    jobs = []
    for donor in donors:
        for mod in ["gex", "atac"]:
            orig = bam_path(donor, mod)
            wasp = wasp_bam_path(donor, mod)
            if orig is not None:
                jobs.append((orig, wasp, snp_records, donor, mod))

    print(f"GEX BAMs will be UMI-deduplicated (UB tag); "
          f"ATAC BAMs counted at read level")

    N = min(multiprocessing.cpu_count(), CFG["N_WORKERS"])
    print(f"Submitting {len(jobs)} jobs ({N} workers)...")

    all_results = []
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=N) as executor:
        futures = {executor.submit(_worker, j): i for i, j in enumerate(jobs)}
        done = 0
        for future in as_completed(futures):
            donor, mod, results = future.result()
            all_results.extend(results)
            done += 1
            elapsed = time.time() - t0
            if done % 5 == 0 or done == len(jobs):
                print(f"  {done}/{len(jobs)}, {len(all_results):,} obs ({elapsed:.0f}s)")

    df = pd.DataFrame(all_results)
    if len(df) == 0:
        print("WARNING: No allele counts produced")
        df = pd.DataFrame(columns=["barcode", "donor", "modality", "snp_id",
                                    "chr", "pos", "ref_count", "alt_count"])

    n_barcodes = df["barcode"].nunique() if len(df) > 0 else 0
    print(f"\nTotal: {len(df):,} obs, {n_barcodes:,} barcodes")

    # Per-modality summary
    for mod in ["gex", "atac"]:
        sub = df[df["modality"] == mod]
        if len(sub) > 0:
            count_type = "UMIs" if mod == "gex" else "reads"
            total_counts = sub["ref_count"].sum() + sub["alt_count"].sum()
            print(f"  {mod.upper()}: {len(sub):,} obs, {sub['barcode'].nunique():,} barcodes, "
                  f"{sub['snp_id'].nunique()} SNPs, {sub['donor'].nunique()} donors, "
                  f"{total_counts:,} total {count_type}")

    # Report barcode overlap with cells.csv
    if len(df) > 0:
        bc_in_counts = set(df["barcode"].unique())
        bc_in_meta = set(metadata["barcode"].unique())
        overlap = bc_in_counts & bc_in_meta
        print(f"  Barcode overlap with cells.csv: {len(overlap):,}/{len(bc_in_counts):,} "
              f"({100 * len(overlap) / len(bc_in_counts):.1f}%)")

    # Save per-barcode counts
    df.to_csv(os.path.join(OUT, "allele_counts_per_barcode.tsv.gz"),
              sep="\t", index=False, compression="gzip")

    # Bulk (donor-level) summary with per-modality + combined
    if len(df) > 0:
        bulk_mod = (df.groupby(["donor", "snp_id", "chr", "pos", "modality"])
                    .agg(ref_count=("ref_count", "sum"), alt_count=("alt_count", "sum"),
                         n_barcodes=("barcode", "nunique"))
                    .reset_index())

        bulk_comb = (df.groupby(["donor", "snp_id", "chr", "pos"])
                     .agg(ref_count=("ref_count", "sum"), alt_count=("alt_count", "sum"),
                          n_barcodes=("barcode", "nunique"))
                     .reset_index())
        bulk_comb["modality"] = "combined"

        bulk = pd.concat([bulk_mod, bulk_comb], ignore_index=True)
        bulk["total"] = bulk["ref_count"] + bulk["alt_count"]
        bulk["alt_frac"] = bulk["alt_count"] / bulk["total"]
        bulk.to_csv(os.path.join(OUT, "allele_counts_bulk.tsv"), sep="\t", index=False)
        print(f"Bulk summary: {len(bulk):,} donor×SNP×modality entries")
    else:
        pd.DataFrame().to_csv(os.path.join(OUT, "allele_counts_bulk.tsv"),
                              sep="\t", index=False)

    print_done("060: Allele Counting", OUT)


if __name__ == "__main__":
    main()
