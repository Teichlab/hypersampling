#!/usr/bin/env python3
"""
030_genotype_boxplots.py — Expression by genotype for P2G-linked genes
=======================================================================

For each SNP that falls within a peak, finds genes above the P2G FDR
threshold, retrieves donor genotypes, and plots expression by genotype.

Independent of model predictions — can run in parallel with 010–020.

Usage:
    source config.sh
    python 030_genotype_boxplots.py
    python 030_genotype_boxplots.py --p2g-fdr 0.05

Outputs:
    results/<key>/<ct>/variants/<label>/genotype_boxplots/<gene>.pdf
    results/030_boxplots/batch/<timestamp>/summary.csv
"""

import argparse
import csv
import os
import sys
import time
from collections import defaultdict
from datetime import datetime

import numpy as np

import pipeline_config as cfg

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# ---------------------------------------------------------------------------
# P2G gene lookup (peak-overlapping)
# ---------------------------------------------------------------------------

def get_p2g_genes_at_snp(chrom, pos_0based, cell_type, cell_type_key, fdr_thresh):
    """Find P2G-linked genes for peaks overlapping the variant."""
    links = cfg.load_p2g_links(chrom, pos_0based, pos_0based + 1,
                                cell_type, cell_type_key)
    # Filter to peaks that actually contain the SNP
    result = []
    for link in links:
        if link["peak_start"] <= pos_0based < link["peak_end"]:
            if link["fdr"] < fdr_thresh:
                result.append(link)
    # Deduplicate by gene, keep strongest
    best = {}
    for link in result:
        gn = link["gene_name"]
        if gn not in best or abs(link["correlation"]) > abs(best[gn]["correlation"]):
            best[gn] = link
    return sorted(best.values(), key=lambda x: -abs(x["correlation"]))


# ---------------------------------------------------------------------------
# Expression pseudobulking
# ---------------------------------------------------------------------------

def get_donor_expression(adata, cell_type, cell_type_key, gene_name):
    """Return {donor: mean_expression} for a gene in a cell type."""
    if cell_type_key not in adata.obs.columns:
        return {}
    ct_mask = (adata.obs[cell_type_key] == cell_type).values
    if ct_mask.sum() == 0:
        return {}
    gene_names = (list(adata.var["gene_name"].values)
                  if "gene_name" in adata.var.columns
                  else list(adata.var_names))
    if gene_name not in gene_names:
        return {}
    gene_idx = gene_names.index(gene_name)
    vals = adata.X[ct_mask, gene_idx]
    if hasattr(vals, 'toarray'):
        vals = vals.toarray().flatten()
    else:
        vals = np.asarray(vals).flatten()
    donors = adata.obs[ct_mask]["donor"].values
    donor_means = {}
    for donor in sorted(set(donors)):
        dmask = donors == donor
        if dmask.sum() > 0:
            donor_means[donor] = float(np.mean(vals[dmask]))
    return donor_means


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------

def plot_genotype_boxplot(donor_expr, donor_geno, gene_name, variant_label,
                          cell_type, ref, alt, corr=None, fdr=None,
                          out_path=None, dpi=200):
    """Boxplot of expression by genotype."""
    geno_order = [f"{ref}/{ref}", f"{ref}/{alt}", f"{alt}/{alt}"]
    groups = {g: [] for g in geno_order}
    for donor, expr in donor_expr.items():
        geno = donor_geno.get(donor)
        if geno in groups:
            groups[geno].append(expr)

    colours = ["#4A90D9", "#9B59B6", "#D62839"]
    fig, ax = plt.subplots(figsize=(4, 4.5), constrained_layout=True)

    for i, geno in enumerate(geno_order):
        values = groups[geno]
        if values:
            bp = ax.boxplot([values], positions=[i], widths=0.5,
                            patch_artist=True, showfliers=False,
                            boxprops=dict(facecolor=colours[i], alpha=0.3, edgecolor=colours[i]),
                            whiskerprops=dict(color=colours[i]),
                            capprops=dict(color=colours[i]),
                            medianprops=dict(color=colours[i], lw=2))
            jitter = np.random.default_rng(42).uniform(-0.12, 0.12, len(values))
            ax.scatter(np.full(len(values), i) + jitter, values,
                       s=30, color=colours[i], edgecolors="white",
                       linewidths=0.5, zorder=3, alpha=0.8)

    # Spearman correlation
    from scipy import stats
    dosage_map = {f"{ref}/{ref}": 0, f"{ref}/{alt}": 1, f"{alt}/{alt}": 2}
    dosages, expressions = [], []
    for donor, expr in donor_expr.items():
        geno = donor_geno.get(donor)
        if geno in dosage_map:
            dosages.append(dosage_map[geno])
            expressions.append(expr)

    title_parts = [f"{gene_name}", f"{variant_label}", f"({cell_type})"]
    if len(dosages) >= 3:
        rho, pval = stats.spearmanr(dosages, expressions)
        title_parts.append(f"\nρ={rho:.2f}, p={pval:.2e}, n={len(dosages)}")

    ax.set_xticks(range(3))
    ax.set_xticklabels(geno_order, fontsize=10)
    ax.set_ylabel("Mean expression per donor", fontsize=10)
    ax.set_ylim(bottom=0)
    ax.set_title("\n".join([" ".join(title_parts[:3]), title_parts[3] if len(title_parts) > 3 else ""]),
                 fontsize=9)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)

    if corr is not None and fdr is not None:
        ax.text(0.02, 0.98, f"P2G r={corr:.2f}, FDR={fdr:.2e}",
                transform=ax.transAxes, fontsize=7, va="top", color="grey")

    if out_path:
        os.makedirs(os.path.dirname(out_path), exist_ok=True)
        fig.savefig(out_path, dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out_path


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description="030 — Genotype boxplots")
    parser.add_argument("--csv", default=None)
    parser.add_argument("--p2g-fdr", type=float,
                        default=float(os.environ.get("P2G_FDR", "0.1")))
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()

    csv_path = args.csv or os.environ.get("INPUT_CSV",
                os.path.join(cfg.SCRIPT_DIR, "data", "snps", "snps.csv"))
    print(f"Loading: {csv_path}")
    rows = cfg.load_input_csv(csv_path)
    print(f"  {len(rows)} rows, P2G FDR < {args.p2g_fdr}")

    # Load h5ad
    import scanpy as sc
    print(f"  Loading h5ad: {cfg.GEX_H5AD}")
    adata = sc.read_h5ad(cfg.GEX_H5AD, backed="r")

    all_summaries = []
    t_start = time.time()

    seen = set()
    for row in rows:
        chrom, pos, ref, alt = row["chrom"], row["pos"], row["ref"], row["alt"]
        key, cell_type = row["level"], row["group"]
        dedup_key = (chrom, pos, ref, alt, key, cell_type)
        if dedup_key in seen:
            continue
        seen.add(dedup_key)

        v = cfg.Variant(chrom, pos, ref, alt)
        ct = cfg.CellType(cell_type, key)
        vdir = ct.variant_dir(v)

        # Find P2G-linked genes
        genes = get_p2g_genes_at_snp(chrom, pos, cell_type, key, args.p2g_fdr)
        if not genes:
            continue

        # Get genotypes
        donor_geno = cfg.get_donor_genotypes(chrom, pos + 1, ref, alt)
        if not donor_geno:
            continue

        print(f"  {v.display} ({cell_type}): {len(genes)} P2G gene(s)")

        for link in genes:
            gene_name = link["gene_name"]
            donor_expr = get_donor_expression(adata, cell_type, key, gene_name)
            if not donor_expr:
                continue

            out_path = os.path.join(vdir, "genotype_boxplots", f"{gene_name}.pdf")
            plot_genotype_boxplot(
                donor_expr, donor_geno, gene_name, v.label,
                cell_type, ref, alt,
                corr=link["correlation"], fdr=link["fdr"],
                out_path=out_path)

            print(f"    {gene_name}: r={link['correlation']:.2f}, "
                  f"FDR={link['fdr']:.2e}")

            all_summaries.append({
                "snp_id_full": row["snp_id_full"],
                "level": key, "group": cell_type,
                "gene": gene_name,
                "p2g_correlation": f"{link['correlation']:.4f}",
                "p2g_fdr": f"{link['fdr']:.2e}",
                "plot_path": out_path,
            })

    if all_summaries:
        batch_dir = cfg.make_batch_dir("030_boxplots")
        summary_path = os.path.join(batch_dir, "summary.csv")
        with open(summary_path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=all_summaries[0].keys())
            writer.writeheader()
            writer.writerows(all_summaries)
        print(f"\nBatch summary: {summary_path}")

    print(f"\nDone. {len(all_summaries)} boxplots in {time.time()-t_start:.0f}s")


if __name__ == "__main__":
    main()
