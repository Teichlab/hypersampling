#!/usr/bin/env python3
"""
download_gwas_sumstats.py — Download and index GWAS summary statistics
=======================================================================

Downloads harmonised summary statistics from the GWAS Catalog FTP for a
set of champion studies (one per trait), standardises the column format,
sorts by chr:pos, bgzips, tabix-indexes, and validates that all ASA SNPs
are present.

Must be run from a node with internet access (login node, not compute).
Requires: wget, bgzip, tabix (from htslib).

Usage:
    python download_gwas_sumstats.py --outdir ./data/gwas_sumstats
    python download_gwas_sumstats.py --outdir ./data/gwas_sumstats --snps ./data/snps/snps.csv
    python download_gwas_sumstats.py --outdir ./data/gwas_sumstats --download-only
    python download_gwas_sumstats.py --outdir ./data/gwas_sumstats --index-only

Output structure:
    <outdir>/
        studies.tsv                              study manifest
        GCST90310293/
            raw/                                 raw download
            GCST90310293.sumstats.tsv.bgz        standardised, sorted, bgzipped
            GCST90310293.sumstats.tsv.bgz.tbi    tabix index
        GCST90624413/ ...
        GCST90132314/ ...
"""

import argparse
import csv
import gzip
import os
import re
import shutil
import subprocess
import sys


# =====================================================================
# Champion studies — one per trait
# =====================================================================

CHAMPION_STUDIES = [
    {
        "study_id": "GCST90310293",
        "efo_id": "EFO_0000266",
        "trait": "Calcific aortic valve stenosis",
    },
    {
        "study_id": "GCST90624413",
        "efo_id": "EFO_0000275",
        "trait": "Atrial fibrillation",
    },
    {
        "study_id": "GCST90132314",
        "efo_id": "EFO_0001645",
        "trait": "Coronary artery disease",
    },
]


# =====================================================================
# URL construction
# =====================================================================

def gwas_catalog_ftp_url(study_id):
    """
    Construct the GWAS Catalog FTP URL for a study's harmonised directory.

    GWAS Catalog groups studies in ranges of 1000:
        GCST90310001-GCST90311000/GCST90310293/harmonised/
    """
    prefix = study_id.rstrip("0123456789")
    num = int(study_id[len(prefix):])
    n_digits = len(study_id) - len(prefix)
    group_start = ((num - 1) // 1000) * 1000 + 1
    group_end = group_start + 999
    range_str = (f"{prefix}{group_start:0{n_digits}d}-"
                 f"{prefix}{group_end:0{n_digits}d}")
    base = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics"
    return f"{base}/{range_str}/{study_id}/harmonised/"


# =====================================================================
# Download
# =====================================================================

def download_study(study_id, outdir):
    """Download harmonised summary statistics for one study."""
    url = gwas_catalog_ftp_url(study_id)
    raw_dir = os.path.join(outdir, study_id, "raw")
    os.makedirs(raw_dir, exist_ok=True)

    print(f"  URL: {url}")
    print(f"  Downloading to: {raw_dir}")

    try:
        result = subprocess.run(
            ["wget", "-r", "-np", "-nH", "--cut-dirs=7",
             "-A", "*.tsv.gz",
             "-P", raw_dir,
             "--no-check-certificate",
             url],
            capture_output=True, text=True, timeout=1200)

        if result.returncode == 0:
            files = _find_sumstat_files(raw_dir)
            if files:
                print(f"  Downloaded {len(files)} file(s):")
                for f in files:
                    size = os.path.getsize(f) / (1024 * 1024)
                    print(f"    {os.path.basename(f)} ({size:.0f} MB)")
                return files

        print(f"  wget exit code: {result.returncode}")
        if result.stderr:
            # Print last few lines of stderr
            for line in result.stderr.strip().split("\n")[-5:]:
                print(f"  {line}")
    except FileNotFoundError:
        print("  wget not found")
    except subprocess.TimeoutExpired:
        print("  wget timed out (1200s)")

    print(f"\n  === MANUAL DOWNLOAD REQUIRED ===")
    print(f"  Download .tsv.gz file(s) from:")
    print(f"    {url}")
    print(f"  Place them in:")
    print(f"    {raw_dir}")
    print(f"  Then re-run with --index-only")
    return []


def _find_sumstat_files(directory):
    """Find all .tsv.gz files recursively."""
    files = []
    if not os.path.isdir(directory):
        return files
    for root, _, fnames in os.walk(directory):
        for fn in fnames:
            if fn.endswith(".tsv.gz"):
                files.append(os.path.join(root, fn))
    return sorted(files)


# =====================================================================
# Standardisation
# =====================================================================

COLUMN_ALIASES = {
    "chrom": ["hm_chrom", "chromosome", "chr", "#chrom", "chrom",
              "hm_chromosome"],
    "pos":   ["hm_pos", "base_pair_location", "hm_bp", "pos", "position",
              "bp"],
    "ref":   ["hm_other_allele", "other_allele", "ref",
              "reference_allele", "non_effect_allele", "a2", "allele2"],
    "alt":   ["hm_effect_allele", "effect_allele", "alt", "a1",
              "allele1"],
    "beta":  ["hm_beta", "beta", "effect_size", "log_or"],
    "se":    ["standard_error", "se", "hm_se", "stderr"],
    "pval":  ["p_value", "pval", "p", "hm_pval", "pvalue", "p.value"],
    "af":    ["hm_effect_allele_frequency", "effect_allele_frequency",
              "eaf", "af", "frequency"],
}


def _resolve_columns(header):
    """Map actual column names to standardised names."""
    header_lower = {h.lower().strip(): h for h in header}
    mapping = {}
    for std_name, aliases in COLUMN_ALIASES.items():
        for alias in aliases:
            if alias.lower() in header_lower:
                mapping[std_name] = header_lower[alias.lower()]
                break
    return mapping


def standardise_study(study_id, raw_files, outdir):
    """
    Read raw harmonised file, standardise columns, sort, bgzip, tabix.

    Output columns: #chr  pos  ref  alt  beta  se  pval  af
    All positions are 1-based (matching VCF/GWAS Catalog convention).
    """
    study_dir = os.path.join(outdir, study_id)
    out_bgz = os.path.join(study_dir, f"{study_id}.sumstats.tsv.bgz")
    out_tbi = out_bgz + ".tbi"

    if os.path.exists(out_bgz) and os.path.exists(out_tbi):
        print(f"  Already indexed: {out_bgz}")
        return out_bgz

    if not raw_files:
        raw_files = _find_sumstat_files(os.path.join(study_dir, "raw"))
    if not raw_files:
        print(f"  ERROR: no raw files found for {study_id}")
        return None

    # Pick the largest file (usually the harmonised one)
    raw_file = max(raw_files, key=os.path.getsize)
    raw_size = os.path.getsize(raw_file) / (1024 * 1024)
    print(f"  Input: {os.path.basename(raw_file)} ({raw_size:.0f} MB)")

    # Peek at header
    with gzip.open(raw_file, "rt") as f:
        for line in f:
            if not line.startswith("##"):
                header_line = line
                break
        header = header_line.strip().split("\t")

    col_map = _resolve_columns(header)
    required = {"chrom", "pos", "pval"}
    missing = required - set(col_map.keys())
    if missing:
        print(f"  ERROR: cannot resolve columns: {missing}")
        print(f"  Available: {header[:15]}...")
        print(f"  Resolved: {col_map}")
        return None

    print(f"  Column mapping:")
    for std, actual in sorted(col_map.items()):
        print(f"    {std:<6s} <- {actual}")

    # Parse and write temp TSV
    tmp_tsv = os.path.join(study_dir, f"{study_id}.tmp.tsv")
    valid_chroms = {str(i) for i in range(1, 23)} | {"X", "Y"}
    n_written = 0
    n_skipped = 0

    with gzip.open(raw_file, "rt") as fin, open(tmp_tsv, "w") as fout:
        reader = csv.DictReader(fin, delimiter="\t")
        fout.write("#chr\tpos\tref\talt\tbeta\tse\tpval\taf\n")

        for row in reader:
            chrom = row.get(col_map.get("chrom", ""), "").strip()
            if not chrom:
                n_skipped += 1
                continue
            if not chrom.startswith("chr"):
                chrom = f"chr{chrom}"
            if chrom.replace("chr", "") not in valid_chroms:
                n_skipped += 1
                continue

            try:
                pos = int(row.get(col_map.get("pos", ""), "0"))
            except (ValueError, TypeError):
                n_skipped += 1
                continue
            if pos <= 0:
                n_skipped += 1
                continue

            pval_str = row.get(col_map.get("pval", ""), "")
            if pval_str in ("", "NA", "nan", "NaN", "None", "."):
                n_skipped += 1
                continue
            try:
                pval = float(pval_str)
                if pval <= 0:
                    pval = 5e-324
            except (ValueError, TypeError):
                n_skipped += 1
                continue

            ref = row.get(col_map.get("ref", ""), ".").strip() or "."
            alt = row.get(col_map.get("alt", ""), ".").strip() or "."
            beta = row.get(col_map.get("beta", ""), ".").strip() or "."
            se = row.get(col_map.get("se", ""), ".").strip() or "."
            af = row.get(col_map.get("af", ""), ".").strip() or "."

            fout.write(f"{chrom}\t{pos}\t{ref}\t{alt}"
                       f"\t{beta}\t{se}\t{pval}\t{af}\n")
            n_written += 1

    print(f"  Parsed: {n_written:,} variants, {n_skipped:,} skipped")

    if n_written == 0:
        print(f"  ERROR: no variants written")
        os.remove(tmp_tsv)
        return None

    # Sort by chr then pos
    print(f"  Sorting...")
    sorted_tsv = os.path.join(study_dir, f"{study_id}.sorted.tsv")
    subprocess.run(
        f"head -1 {tmp_tsv} > {sorted_tsv} && "
        f"tail -n +2 {tmp_tsv} | sort -k1,1V -k2,2n >> {sorted_tsv}",
        shell=True, check=True)
    os.remove(tmp_tsv)

    # bgzip
    print(f"  Compressing...")
    with open(out_bgz, "wb") as fout:
        subprocess.run(["bgzip", "-c", sorted_tsv], stdout=fout, check=True)
    os.remove(sorted_tsv)

    # tabix
    print(f"  Indexing...")
    subprocess.run(
        ["tabix", "-s", "1", "-b", "2", "-e", "2", "-S", "1", out_bgz],
        check=True)

    size_mb = os.path.getsize(out_bgz) / (1024 * 1024)
    print(f"  Done: {out_bgz} ({size_mb:.0f} MB)")
    return out_bgz


# =====================================================================
# Validation
# =====================================================================

def validate_snps(study_id, efo_id, bgz_path, snps_csv):
    """Check that ASA SNPs for this trait are present in the summary stats."""
    if not snps_csv or not os.path.exists(snps_csv):
        print(f"  Skipping validation (no snps.csv)")
        return

    import pandas as pd
    snps = pd.read_csv(snps_csv)
    trait_snps = snps[snps["efo_id"] == efo_id].drop_duplicates(
        subset=["snp_id_full"])

    if len(trait_snps) == 0:
        print(f"  No ASA SNPs for {efo_id}")
        return

    print(f"  Validating {len(trait_snps)} ASA SNPs...")

    n_found = 0
    n_missing = 0

    for _, row in trait_snps.iterrows():
        snp_id = row["snp_id_full"]
        parts = snp_id.replace(":", "_").split("_")
        chrom = parts[0]
        pos = parts[1]
        region = f"{chrom}:{pos}-{pos}"

        try:
            result = subprocess.run(
                ["tabix", bgz_path, region],
                capture_output=True, text=True, timeout=10)
            if result.stdout.strip():
                n_found += 1
            else:
                n_missing += 1
                print(f"    MISSING: {snp_id}")
        except Exception as e:
            n_missing += 1
            print(f"    ERROR: {snp_id}: {e}")

    status = "OK" if n_missing == 0 else "WARNING"
    print(f"  Validation: {n_found}/{n_found + n_missing} found [{status}]")


# =====================================================================
# Manifest
# =====================================================================

def write_manifest(outdir):
    """Write studies.tsv manifest."""
    path = os.path.join(outdir, "studies.tsv")
    with open(path, "w") as f:
        f.write("study_id\tefo_id\ttrait\tsumstats_path\n")
        for study in CHAMPION_STUDIES:
            sid = study["study_id"]
            bgz = os.path.join(outdir, sid, f"{sid}.sumstats.tsv.bgz")
            exists = os.path.exists(bgz)
            status = "OK" if exists else "MISSING"
            f.write(f"{sid}\t{study['efo_id']}\t{study['trait']}\t{bgz}\n")
            print(f"  [{status}] {sid}  {study['efo_id']}  {study['trait']}")
    print(f"\n  Manifest: {path}")


# =====================================================================
# Main
# =====================================================================

def main():
    parser = argparse.ArgumentParser(
        description="Download and index GWAS summary statistics")
    parser.add_argument("--outdir", required=True,
                        help="Output directory")
    parser.add_argument("--snps", default=None,
                        help="snps.csv for validation")
    parser.add_argument("--download-only", action="store_true",
                        help="Download only, skip indexing")
    parser.add_argument("--index-only", action="store_true",
                        help="Index only (already downloaded)")
    args = parser.parse_args()

    os.makedirs(args.outdir, exist_ok=True)

    for tool in ["bgzip", "tabix"]:
        if shutil.which(tool) is None:
            print(f"ERROR: {tool} not found. Install htslib.",
                  file=sys.stderr)
            sys.exit(1)

    print("=" * 60)
    print("  GWAS Summary Statistics: Download & Index")
    print("=" * 60)
    print(f"  Output:  {args.outdir}")
    print(f"  Studies: {len(CHAMPION_STUDIES)}")
    for s in CHAMPION_STUDIES:
        print(f"    {s['study_id']}  {s['efo_id']}  {s['trait']}")
    print()

    # URLs for reference
    print("  FTP URLs:")
    for s in CHAMPION_STUDIES:
        print(f"    {s['study_id']}: {gwas_catalog_ftp_url(s['study_id'])}")
    print()

    # Download
    if not args.index_only:
        print("=" * 60)
        print("  Step 1: Download")
        print("=" * 60)
        for study in CHAMPION_STUDIES:
            sid = study["study_id"]
            print(f"\n--- {sid} ({study['trait']}) ---")

            bgz = os.path.join(args.outdir, sid, f"{sid}.sumstats.tsv.bgz")
            if os.path.exists(bgz):
                print(f"  Already processed, skipping download")
                continue

            raw_files = _find_sumstat_files(
                os.path.join(args.outdir, sid, "raw"))
            if raw_files:
                print(f"  Already downloaded: {len(raw_files)} file(s)")
            else:
                download_study(sid, args.outdir)

    if args.download_only:
        print("\nDownload step complete.")
        print("Re-run with --index-only to standardise and index.")
        return

    # Standardise + Index
    print()
    print("=" * 60)
    print("  Step 2: Standardise & Index")
    print("=" * 60)
    for study in CHAMPION_STUDIES:
        sid = study["study_id"]
        print(f"\n--- {sid} ({study['trait']}) ---")
        raw_files = _find_sumstat_files(
            os.path.join(args.outdir, sid, "raw"))
        bgz = standardise_study(sid, raw_files, args.outdir)
        if bgz:
            validate_snps(sid, study["efo_id"], bgz, args.snps)

    # Manifest
    print()
    print("=" * 60)
    print("  Summary")
    print("=" * 60)
    write_manifest(args.outdir)

    print()
    print("  Add to config.sh:")
    print(f'    GWAS_SUMSTATS_DIR="{os.path.abspath(args.outdir)}"')
    print(f'    export GWAS_SUMSTATS_DIR')
    print()
    print("=" * 60)
    print("  Done")
    print("=" * 60)


if __name__ == "__main__":
    main()
