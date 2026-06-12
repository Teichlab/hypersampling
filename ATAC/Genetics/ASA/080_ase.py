#!/usr/bin/env python3
"""080: ASE/ASA testing at all analysis levels."""

import os
import numpy as np
import pandas as pd
from scipy import stats
from scipy.special import gammaln, betaln
from scipy.optimize import minimize
from statsmodels.stats.multitest import multipletests
import warnings; warnings.filterwarnings("ignore")

from pipeline_config import (CFG, load_metadata, get_level_groups,
                              results_path, print_header, print_done)


def bb_logpmf(k, n, a, b):
    return (gammaln(n+1) - gammaln(k+1) - gammaln(n-k+1) +
            betaln(k+a, n-k+b) - betaln(a, b))

def bb_nll(params, k, n):
    a, b = np.exp(params[0]), np.exp(params[1])
    return -np.sum(bb_logpmf(k, n, a, b))

def bb_nll_null(params, k, n):
    s = np.exp(params[0])
    return -np.sum(bb_logpmf(k, n, s, s))


def test_ase(alt, ref, min_reads, min_donors):
    total = alt + ref
    mask = total >= min_reads
    k, n = alt[mask].astype(float), total[mask].astype(float)
    if len(k) < min_donors or n.sum() == 0:
        return None
    af = k.sum() / n.sum()
    binom_p = stats.binomtest(int(k.sum()), int(n.sum()), 0.5).pvalue
    try:
        r_alt = minimize(bb_nll, [0, 0], args=(k, n), method="L-BFGS-B")
        r_null = minimize(bb_nll_null, [0], args=(k, n), method="L-BFGS-B")
        lrt = 2 * (r_null.fun - r_alt.fun)
        bb_p = stats.chi2.sf(max(lrt, 0), df=1)
        a, b = np.exp(r_alt.x)
        bb_af = a / (a + b)
    except Exception:
        bb_p, bb_af = np.nan, np.nan

    # Donor agreement: fraction of donors whose individual alt fraction
    # falls on the same side of 0.5 as the pooled alt fraction
    donor_af = k / n
    if af >= 0.5:
        n_agree = int((donor_af >= 0.5).sum())
    else:
        n_agree = int((donor_af < 0.5).sum())
    n_testable = int(mask.sum())
    donor_agree_frac = n_agree / n_testable if n_testable > 0 else np.nan

    return {"n_donors": n_testable, "total_ref": int(ref[mask].sum()),
            "total_alt": int(alt[mask].sum()), "total_reads": int(n.sum()),
            "pooled_alt_frac": af,
            "log2fc": np.log2(af / (1-af)) if 0 < af < 1 else 0,
            "binomial_pval": binom_p, "betabinom_pval": bb_p, "betabinom_alt_frac": bb_af,
            "n_agree": n_agree, "donor_agree_frac": donor_agree_frac}


def run_level(pb_df, het_lookup, level, group_col=None):
    """Run ASE tests for one level.

    Pre-filters each SNP × group × modality triplet BEFORE running the
    beta-binomial test, so underpowered / inconsistent tests never produce
    p-values and never enter FDR correction.

    Pre-filter criteria (from config.sh):
      - ≥ ASE_MIN_DONOR donors with ≥ ASE_MIN_READS reads each
      - donor agreement fraction ≥ ASE_MIN_AGREE_FRAC
    """
    results = []
    groups = sorted(pb_df[group_col].unique()) if group_col else [None]
    modalities = [m for m in ["gex", "atac"] if m in pb_df["modality"].unique()]

    min_reads = CFG["ASE_MIN_READS"]
    min_donor = CFG["ASE_MIN_DONOR"]
    min_agree = CFG["ASE_MIN_AGREE_FRAC"]

    n_skipped_no_data = 0
    n_skipped_donors = 0
    n_skipped_agree = 0

    for group in groups:
        grp = pb_df[pb_df[group_col] == group] if group else pb_df
        for mod in modalities:
            mod_df = grp[grp["modality"] == mod]
            for snp_id, het_donors in het_lookup.items():
                snp = mod_df[(mod_df["snp_id"] == snp_id) & (mod_df["donor"].isin(het_donors))]
                if len(snp) == 0:
                    n_skipped_no_data += 1
                    continue

                alt = snp["alt_count"].values
                ref = snp["ref_count"].values
                total = alt + ref
                reads_ok = total >= min_reads
                n_testable = int(reads_ok.sum())

                # Pre-filter 1: enough donors with sufficient reads
                if n_testable < min_donor:
                    n_skipped_donors += 1
                    continue

                # Pre-filter 2: donor agreement fraction
                alt_ok = alt[reads_ok].astype(float)
                total_ok = total[reads_ok].astype(float)
                pooled_af = alt_ok.sum() / total_ok.sum()
                donor_af = alt_ok / total_ok
                if pooled_af >= 0.5:
                    n_agree_pre = int((donor_af >= 0.5).sum())
                else:
                    n_agree_pre = int((donor_af < 0.5).sum())
                if n_agree_pre / n_testable < min_agree:
                    n_skipped_agree += 1
                    continue

                # Run the full beta-binomial test
                r = test_ase(alt, ref, min_reads, min_donor)
                if r is None:
                    n_skipped_donors += 1
                    continue
                r["snp_id"] = snp_id
                r["modality"] = mod
                r["group"] = group if group else "bulk"
                results.append(r)

    df = pd.DataFrame(results)
    print(f"    Tested: {len(results)}, skipped: "
          f"{n_skipped_no_data} no data, "
          f"{n_skipped_donors} too few donors, "
          f"{n_skipped_agree} low agreement")

    if len(df) == 0:
        return df

    # FDR within each group × modality — NaN-safe
    for test in ["binomial", "betabinom"]:
        df[f"{test}_fdr"] = np.nan
        for mod in modalities:
            for g in df["group"].unique():
                mask = (df["modality"] == mod) & (df["group"] == g)
                pvals = df.loc[mask, f"{test}_pval"].values
                valid = ~np.isnan(pvals)
                fdr = np.full(len(pvals), np.nan)
                if valid.sum() > 0:
                    _, fdr[valid], _, _ = multipletests(pvals[valid], method="fdr_bh")
                df.loc[mask, f"{test}_fdr"] = fdr
    return df


def _build_snp_annot(geno_dir):
    """Build SNP annotation lookup from snp_master.tsv."""
    snp_master = pd.read_csv(os.path.join(geno_dir, "snp_master.tsv"), sep="\t")
    snp_master["snp_id_full"] = (snp_master["chr"] + ":" +
                                  snp_master["pos"].astype(str) + ":" +
                                  snp_master["ref"].fillna("") + "_" +
                                  snp_master["alt"].fillna(""))
    annot_cols = ["snp_id", "snp_id_full"]
    for col in ["pip", "trait", "efo_id", "gnomad_af", "maf"]:
        if col in snp_master.columns:
            annot_cols.append(col)
    return snp_master[annot_cols].copy()


def main():
    print_header("080: ASE/ASA")
    geno_df = pd.read_csv(os.path.join(results_path("genotype"), "genotype_matrix.tsv"), sep="\t")
    snp_annot = _build_snp_annot(results_path("genotype"))
    metadata, donors, levels = load_metadata()
    donor_cols = [c for c in geno_df.columns if c in donors]

    # Het lookup: which donors are heterozygous at each SNP
    geno_long = geno_df.melt(id_vars=["snp_id"], value_vars=donor_cols,
                              var_name="donor", value_name="genotype")
    het_lookup = geno_long[geno_long["genotype"] == 1].groupby("snp_id")["donor"].apply(list).to_dict()
    n_het_snps = len(het_lookup)
    mean_het = np.mean([len(v) for v in het_lookup.values()]) if het_lookup else 0
    print(f"Het SNPs: {n_het_snps}, mean het donors/SNP: {mean_het:.1f}")

    # Collect summary lines
    summary = []
    summary.append("=" * 60)
    summary.append("  080: ASE/ASA Summary")
    summary.append("=" * 60)
    summary.append("")
    summary.append(f"Cells: {len(metadata):,}, Donors: {len(donors)}")
    summary.append(f"Analysis levels: {', '.join(levels)}")
    summary.append(f"Het SNPs: {n_het_snps}, mean het donors/SNP: {mean_het:.1f}")
    summary.append(f"")
    summary.append(f"Parameters:")
    summary.append(f"  ASE_FDR_THRESH       = {CFG['ASE_FDR_THRESH']}")
    summary.append(f"  ASE_MIN_READS        = {CFG['ASE_MIN_READS']}")
    summary.append(f"  ASE_MIN_DONOR        = {CFG['ASE_MIN_DONOR']}")
    summary.append(f"  ASE_MIN_AGREE_FRAC   = {CFG['ASE_MIN_AGREE_FRAC']}")

    fdr_thresh = CFG["ASE_FDR_THRESH"]

    for level in levels:
        OUT = results_path("ase", level)
        pb_path = os.path.join(results_path("pseudobulk", level), "pseudobulk.tsv.gz")
        if not os.path.exists(pb_path):
            print(f"  {level}: no pseudobulk found, skipping")
            summary.append(f"\n--- {level}: no pseudobulk found, skipped ---")
            continue

        pb = pd.read_csv(pb_path, sep="\t", compression="gzip")
        group_col = None if level == "bulk" else level

        print(f"\n=== {level} ===")
        print(f"  Pseudobulk rows: {len(pb):,}, donors: {pb['donor'].nunique()}, "
              f"SNPs: {pb['snp_id'].nunique()}")

        results = run_level(pb, het_lookup, level, group_col)

        summary.append(f"\n{'=' * 60}")
        summary.append(f"  {level}")
        summary.append(f"{'=' * 60}")
        summary.append(f"Pseudobulk rows: {len(pb):,}, donors: {pb['donor'].nunique()}, "
                       f"SNPs: {pb['snp_id'].nunique()}")

        if len(results) > 0:
            # Add SNP annotations and level
            results = results.merge(snp_annot, on="snp_id", how="left")
            results["level"] = level

            results.to_csv(os.path.join(OUT, "ase_results.tsv"), sep="\t", index=False)

            for mod in ["gex", "atac"]:
                mod_r = results[results["modality"] == mod]
                n_tested = len(mod_r)
                n_sig = (mod_r["betabinom_fdr"] < fdr_thresh).sum()
                print(f"  {mod.upper()}: {n_tested} tested, {n_sig} hits "
                      f"(FDR<{fdr_thresh})")
                summary.append(f"  {mod.upper()}: {n_tested} tested, {n_sig} sig (FDR<{fdr_thresh})")

                # List significant hits in summary
                sig = mod_r[mod_r["betabinom_fdr"] < fdr_thresh].copy()
                if len(sig) > 0:
                    sig = sig.sort_values("betabinom_fdr")
                    summary.append("")
                    label = "ASE" if mod == "gex" else "ASA"
                    summary.append(f"  Significant {label} hits ({mod.upper()}):")
                    summary.append(f"  {'snp_id':<25s} {'group':<25s} {'alt_frac':>8s} "
                                   f"{'log2fc':>7s} {'FDR':>10s} {'donors':>6s} {'agree':>6s}")
                    summary.append(f"  {'-'*25} {'-'*25} {'-'*8} {'-'*7} {'-'*10} {'-'*6} {'-'*6}")
                    for _, r in sig.iterrows():
                        snp_label = r.get("snp_id_full", r["snp_id"])
                        if pd.isna(snp_label):
                            snp_label = r["snp_id"]
                        summary.append(
                            f"  {str(snp_label):<25s} {str(r['group']):<25s} "
                            f"{r['pooled_alt_frac']:8.3f} {r['log2fc']:7.2f} "
                            f"{r['betabinom_fdr']:10.2e} {int(r['n_donors']):6d} "
                            f"{r['donor_agree_frac']:6.2f}")
                    summary.append("")
        else:
            pd.DataFrame().to_csv(os.path.join(OUT, "ase_results.tsv"), sep="\t", index=False)
            print(f"  No testable SNPs")
            summary.append("  No testable SNPs")

    # Write summary
    summary.append("")
    summary.append("=" * 60)
    summary.append("  080: ASE/ASA COMPLETE")
    summary.append(f"  Outputs: {results_path('ase')}")
    summary.append("=" * 60)

    summary_path = os.path.join(results_path("ase"), "summary.txt")
    with open(summary_path, "w") as f:
        f.write("\n".join(summary) + "\n")
    print(f"\nSummary written to {summary_path}")

    print_done("080: ASE/ASA", results_path("ase"))


if __name__ == "__main__":
    main()
