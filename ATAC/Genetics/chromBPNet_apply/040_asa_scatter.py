#!/usr/bin/env python3
"""
040_asa_scatter.py — Observed vs predicted ALT fraction scatter plot
=====================================================================

Plots observed allele-specific accessibility (x-axis, pooled ALT fraction
from the input CSV) against ChromBPNet-predicted ALT fraction (y-axis,
computed as counts_alt / (counts_ref + counts_alt) from 010 output).

Both axes are ALT fractions in [0, 1], centred on 0.5 (no allelic bias).

Reads the ORIGINAL input CSV (not the 010 summary) because it needs the
observed ASA columns.  Predictions are looked up per-variant from the
metadata.json files written by 010.

Usage:
    source config.sh
    python 040_asa_scatter.py
    python 040_asa_scatter.py --csv ./data/snps/snps.csv

Outputs:
    results/040_asa_scatter/batch/<timestamp>/
        asa_vs_predicted_colour.pdf/png   scatter coloured by cell type
        asa_vs_predicted_bw.pdf/png       scatter without group colouring
        asa_vs_predicted.html             interactive Plotly scatter
        asa_vs_predicted_data.csv
"""

import argparse
import csv
import json
import os
import sys

import numpy as np

import pipeline_config as cfg

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

try:
    import plotly.graph_objects as go
    HAS_PLOTLY = True
except ImportError:
    HAS_PLOTLY = False


def main():
    parser = argparse.ArgumentParser(description="040 — ASA vs predicted scatter")
    parser.add_argument("--csv", default=None,
                        help="Original input CSV with observed ASA columns "
                             "(default: $INPUT_CSV)")
    args = parser.parse_args()

    csv_path = args.csv or os.environ.get("INPUT_CSV",
                os.path.join(cfg.SCRIPT_DIR, "data", "snps", "snps.csv"))

    print(f"Loading original input CSV: {csv_path}")
    rows = cfg.load_input_csv(csv_path)
    print(f"  {len(rows)} variant×cell-type rows")

    data_points = []
    n_no_meta = 0
    n_no_pred = 0
    n_no_obs = 0

    for row in rows:
        v = cfg.Variant(row["chrom"], row["pos"], row["ref"], row["alt"])
        ct = cfg.CellType(row["group"], row["level"])
        vdir = ct.variant_dir(v)
        meta_path = os.path.join(vdir, "metadata.json")

        if not os.path.exists(meta_path):
            n_no_meta += 1
            continue
        with open(meta_path) as f:
            meta = json.load(f)

        # Predicted ALT fraction from ChromBPNet counts
        counts_ref = meta.get("counts_ref_mean")
        counts_alt = meta.get("counts_alt_mean")
        if counts_ref is None or counts_alt is None:
            n_no_pred += 1
            continue
        total = counts_ref + counts_alt
        if total <= 0:
            n_no_pred += 1
            continue
        pred_alt_frac = counts_alt / total

        # Observed ALT fraction from input CSV
        obs_alt_frac = None
        raw = row.get("pooled_alt_frac", "")
        if raw:
            try:
                obs_alt_frac = float(raw)
            except (ValueError, TypeError):
                pass

        if obs_alt_frac is None:
            n_no_obs += 1
            continue

        data_points.append({
            "snp_id_full": row["snp_id_full"],
            "group": row["group"],
            "level": row["level"],
            "observed_alt_frac": obs_alt_frac,
            "predicted_alt_frac": pred_alt_frac,
            "concordant": (obs_alt_frac > 0.5) == (pred_alt_frac > 0.5),
        })

    # Diagnostics
    print(f"\n  Paired data points:    {len(data_points)}")
    if n_no_meta:
        print(f"  Skipped (no metadata): {n_no_meta}  (run 010 first or check paths)")
    if n_no_pred:
        print(f"  Skipped (no pred):     {n_no_pred}")
    if n_no_obs:
        print(f"  Skipped (no observed): {n_no_obs}")

    if not data_points:
        print("\nNo data points with both observed and predicted ALT fraction.")
        if n_no_meta > 0:
            example = rows[0] if rows else None
            if example:
                v = cfg.Variant(example["chrom"], example["pos"],
                                example["ref"], example["alt"])
                ct = cfg.CellType(example["group"], example["level"])
                expected = os.path.join(ct.variant_dir(v), "metadata.json")
                print(f"\n  Debug: first variant {example['snp_id_full']}")
                print(f"    0-based pos: {example['pos']}")
                print(f"    Variant label: {v.label}")
                print(f"    Expected metadata: {expected}")
                print(f"    Exists: {os.path.exists(expected)}")
        sys.exit(1)

    obs = np.array([d["observed_alt_frac"] for d in data_points])
    pred = np.array([d["predicted_alt_frac"] for d in data_points])
    concordant = np.array([d["concordant"] for d in data_points])

    # Stats
    r, pval = stats.pearsonr(obs, pred)
    rho, rho_pval = stats.spearmanr(obs, pred)
    n_concordant = int(concordant.sum())
    n_total = len(concordant)
    pct_concordant = 100 * n_concordant / n_total

    print(f"\n  Pearson r  = {r:.3f} (p = {pval:.2e})")
    print(f"  Spearman ρ = {rho:.3f} (p = {rho_pval:.2e})")
    print(f"  Concordant: {n_concordant}/{n_total} ({pct_concordant:.0f}%)")

    title_str = (f"r={r:.2f}, ρ={rho:.2f}, "
                 f"{n_concordant}/{n_total} ({pct_concordant:.0f}%) concordant")

    groups = sorted(set(d["group"] for d in data_points))
    cmap = plt.colormaps.get_cmap("tab20").resampled(max(len(groups), 1))
    group_to_colour = {g: cmap(i) for i, g in enumerate(groups)}

    batch_dir = cfg.make_batch_dir("040_asa_scatter")

    # ── Helper to draw the base scatter axes ──
    def _setup_axes(ax):
        ax.axhline(0.5, color="grey", lw=0.7, ls="--", alpha=0.4)
        ax.axvline(0.5, color="grey", lw=0.7, ls="--", alpha=0.4)
        ax.set_xlim(0, 1)
        ax.set_ylim(0, 1)
        ax.set_aspect("equal")
        ax.set_xlabel("Observed ALT fraction (ASA)", fontsize=11)
        ax.set_ylabel("Predicted ALT fraction (ChromBPNet)", fontsize=11)
        ax.set_title(title_str, fontsize=10)
        for spine in ["top", "right"]:
            ax.spines[spine].set_visible(False)

    # ── Colour plot (grouped by cell type, with legend) ──
    fig, ax = plt.subplots(figsize=(6, 6))
    for g in groups:
        mask = np.array([d["group"] == g for d in data_points])
        ax.scatter(obs[mask], pred[mask], c=[group_to_colour[g]], label=g,
                   s=30, alpha=0.9, edgecolors="white", linewidths=0.3)
    _setup_axes(ax)
    ax.legend(fontsize=7, loc="upper center", frameon=False,
              bbox_to_anchor=(0.5, -0.08), ncol=min(len(groups), 4))
    fig.subplots_adjust(bottom=0.18)
    fig.savefig(os.path.join(batch_dir, "asa_vs_predicted_colour.pdf"),
                dpi=200, bbox_inches="tight", facecolor="white")
    fig.savefig(os.path.join(batch_dir, "asa_vs_predicted_colour.png"),
                dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    # ── BW plot (single colour, no legend) ──
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.scatter(obs, pred, c="#444444", s=30, alpha=0.7,
               edgecolors="white", linewidths=0.3)
    _setup_axes(ax)
    fig.tight_layout()
    fig.savefig(os.path.join(batch_dir, "asa_vs_predicted_bw.pdf"),
                dpi=200, bbox_inches="tight", facecolor="white")
    fig.savefig(os.path.join(batch_dir, "asa_vs_predicted_bw.png"),
                dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    # ── Interactive Plotly scatter ──
    if HAS_PLOTLY:
        import plotly.graph_objects as go

        # Use a qualitative colour palette
        plotly_colours = [
            "#1f77b4", "#2ca02c", "#9467bd", "#e377c2",
            "#bcbd22", "#17becf", "#ff7f0e", "#d62728",
            "#8c564b", "#7f7f7f", "#aec7e8", "#98df8a",
            "#ff9896", "#c5b0d5", "#ffbb78", "#c49c94",
            "#f7b6d2", "#c7c7c7", "#dbdb8d", "#9edae5",
        ]
        group_to_plotly_colour = {
            g: plotly_colours[i % len(plotly_colours)]
            for i, g in enumerate(groups)
        }

        pfig = go.Figure()

        # Reference lines (no diagonal)
        pfig.add_shape(type="line", x0=0, x1=1, y0=0.5, y1=0.5,
                       line=dict(color="grey", width=0.8, dash="dash"),
                       opacity=0.4)
        pfig.add_shape(type="line", x0=0.5, x1=0.5, y0=0, y1=1,
                       line=dict(color="grey", width=0.8, dash="dash"),
                       opacity=0.4)

        for g in groups:
            g_pts = [d for d in data_points if d["group"] == g]
            g_obs = [d["observed_alt_frac"] for d in g_pts]
            g_pred = [d["predicted_alt_frac"] for d in g_pts]
            g_hover = [
                (f"<b>{d['snp_id_full']}</b><br>"
                 f"Group: {d['group']}<br>"
                 f"Level: {d['level']}<br>"
                 f"Observed ALT frac: {d['observed_alt_frac']:.4f}<br>"
                 f"Predicted ALT frac: {d['predicted_alt_frac']:.4f}<br>"
                 f"Concordant: {d['concordant']}")
                for d in g_pts
            ]
            pfig.add_trace(go.Scatter(
                x=g_obs, y=g_pred, mode="markers",
                name=g,
                marker=dict(size=8, color=group_to_plotly_colour[g],
                            line=dict(width=0.5, color="white")),
                hovertext=g_hover, hoverinfo="text",
            ))

        pfig.update_layout(
            title=dict(text=title_str, font=dict(size=13)),
            xaxis=dict(title="Observed ALT fraction (ASA)",
                       range=[0, 1], constrain="domain"),
            yaxis=dict(title="Predicted ALT fraction (ChromBPNet)",
                       range=[0, 1], scaleanchor="x"),
            width=700, height=700,
            legend=dict(font=dict(size=10)),
            template="plotly_white",
        )

        html_path = os.path.join(batch_dir, "asa_vs_predicted.html")
        pfig.write_html(html_path, include_plotlyjs="cdn")
        print(f"  Interactive plot: {html_path}")
    else:
        print("  Plotly not installed — skipping interactive HTML plot")

    data_path = os.path.join(batch_dir, "asa_vs_predicted_data.csv")
    with open(data_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=data_points[0].keys())
        writer.writeheader()
        writer.writerows(data_points)

    print(f"\nSaved to: {batch_dir}")


if __name__ == "__main__":
    main()
