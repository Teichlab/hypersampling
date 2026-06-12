#!/usr/bin/env python3
"""020: Genotype validation — compare read-based vs VCF genotypes."""

import os
import numpy as np
import pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

from pipeline_config import (CFG, get_donors, vcf_path, results_path,
                              print_header, print_done)


def concordance_stats(vcf_calls, read_calls):
    """
    Compare two arrays of genotypes, ignoring NaN in read_calls (no coverage).

    Returns dict with counts and concordance broken down by true genotype class.
    """
    vcf_calls = np.asarray(vcf_calls, dtype=float)
    read_calls = np.asarray(read_calls, dtype=float)

    # Keep only sites where BOTH have a call
    mask = ~(np.isnan(vcf_calls) | np.isnan(read_calls))
    v = vcf_calls[mask].astype(int)
    r = read_calls[mask].astype(int)

    n_total = len(v)
    n_agree = int((v == r).sum())
    concordance = n_agree / n_total if n_total else np.nan

    # Per-class breakdown
    per_class = {}
    for gt, label in [(0, "hom_ref"), (1, "het"), (2, "hom_alt")]:
        cls_mask = v == gt
        n_cls = int(cls_mask.sum())
        n_cls_agree = int(((v == r) & cls_mask).sum())
        per_class[label] = {
            "n": n_cls,
            "n_agree": n_cls_agree,
            "concordance": n_cls_agree / n_cls if n_cls else np.nan,
        }

    return {
        "n_total": n_total,
        "n_agree": n_agree,
        "concordance": concordance,
        "per_class": per_class,
    }


def print_concordance(label, stats):
    """Pretty-print a concordance summary."""
    if stats["n_total"] == 0:
        print(f"  {label}: no comparable sites")
        return
    pc = stats["per_class"]
    print(f"  {label}: {stats['concordance']*100:.1f}% "
          f"({stats['n_agree']}/{stats['n_total']} sites)")
    for cls in ["hom_ref", "het", "hom_alt"]:
        c = pc[cls]
        if c["n"] > 0:
            print(f"    {cls:10s}: {c['concordance']*100:5.1f}% "
                  f"({c['n_agree']}/{c['n']})")
        else:
            print(f"    {cls:10s}: no VCF calls in this class")


def main():
    print_header("020: Genotype Validation")
    OUT = results_path("genotype_validation")
    GENO = results_path("genotype")

    geno_df = pd.read_csv(os.path.join(GENO, "genotype_matrix.tsv"), sep="\t")
    source_df = pd.read_csv(os.path.join(GENO, "genotype_source_matrix.tsv"), sep="\t")

    # Read-inferred matrices (created by 010)
    read_paths = {
        "combined": os.path.join(GENO, "genotype_matrix_reads_combined.tsv"),
        "gex":      os.path.join(GENO, "genotype_matrix_reads_gex.tsv"),
        "atac":     os.path.join(GENO, "genotype_matrix_reads_atac.tsv"),
    }
    read_dfs = {}
    for key, p in read_paths.items():
        if os.path.exists(p):
            read_dfs[key] = pd.read_csv(p, sep="\t").set_index("snp_id")
        else:
            print(f"  WARNING: {p} not found — skipping {key} concordance")

    donors = get_donors()
    vcf_donors = [d for d in donors if vcf_path(d) is not None]

    if not vcf_donors:
        print("No VCF donors — skipping validation")
        print_done("020: Validation", OUT)
        return

    print(f"VCF donors: {len(vcf_donors)}")
    print(f"Total donors: {len(donors)}")
    print(f"SNPs in genotype matrix: {len(geno_df)}")

    # Extract VCF genotype calls
    comparisons = []
    geno_indexed = geno_df.set_index("snp_id")
    source_indexed = source_df.set_index("snp_id")

    for snp_id in geno_indexed.index:
        for d in vcf_donors:
            src = source_indexed.at[snp_id, d]
            vcf_gt = geno_indexed.at[snp_id, d]
            if src == "vcf" and not pd.isna(vcf_gt):
                comparisons.append({
                    "snp_id": snp_id,
                    "donor": d,
                    "vcf_gt": int(vcf_gt),
                })

    comp_df = pd.DataFrame(comparisons)
    if len(comp_df) == 0:
        print("No VCF genotypes to validate against")
        print_done("020: Validation", OUT)
        return

    print(f"VCF genotype calls available: {len(comp_df)}")

    # Summary per donor (VCF genotype class distribution)
    print(f"\nVCF genotype distribution per donor:")
    for d in vcf_donors:
        d_comp = comp_df[comp_df["donor"] == d]
        gt_counts = d_comp["vcf_gt"].value_counts().sort_index()
        parts = []
        for gt, label in [(0, "hom_ref"), (1, "het"), (2, "hom_alt")]:
            parts.append(f"{gt_counts.get(gt, 0)} {label}")
        print(f"  {d}: {len(d_comp)} calls — {', '.join(parts)}")

    # ── Concordance: VCF vs read-inferred, by modality ───────────────────────
    print(f"\n{'='*60}")
    print(f"  Concordance: VCF vs read-inferred genotypes")
    print(f"{'='*60}")
    print(f"(Only sites with both VCF and read-based calls are counted.)\n")

    # Attach read-inferred genotypes to the comparison table
    for key, read_df in read_dfs.items():
        comp_df[f"read_{key}"] = comp_df.apply(
            lambda r: read_df.at[r["snp_id"], r["donor"]]
                      if r["donor"] in read_df.columns else np.nan,
            axis=1)

    # Overall (all VCF donors pooled)
    print("── Overall (all VCF donors pooled) ──")
    for key in ["combined", "gex", "atac"]:
        if key not in read_dfs:
            continue
        stats = concordance_stats(comp_df["vcf_gt"].values,
                                  comp_df[f"read_{key}"].values)
        print_concordance(f"{key.upper():8s}", stats)
        print()

    # Per-donor breakdown
    print("── Per-donor ──")
    per_donor_rows = []
    for d in vcf_donors:
        d_comp = comp_df[comp_df["donor"] == d]
        print(f"\n  {d}:")
        for key in ["combined", "gex", "atac"]:
            if key not in read_dfs:
                continue
            stats = concordance_stats(d_comp["vcf_gt"].values,
                                      d_comp[f"read_{key}"].values)
            if stats["n_total"] == 0:
                print(f"    {key.upper():8s}: no read coverage")
                continue
            print(f"    {key.upper():8s}: {stats['concordance']*100:5.1f}% "
                  f"({stats['n_agree']}/{stats['n_total']} sites)")
            per_donor_rows.append({
                "donor": d, "modality": key,
                "n_sites": stats["n_total"],
                "n_agree": stats["n_agree"],
                "concordance": stats["concordance"],
            })

    # Save outputs
    comp_df.to_csv(os.path.join(OUT, "vcf_genotypes.tsv"), sep="\t", index=False)
    pd.DataFrame(per_donor_rows).to_csv(
        os.path.join(OUT, "concordance_per_donor.tsv"), sep="\t", index=False)

    print_done("020: Genotype Validation", OUT)


if __name__ == "__main__":
    main()
