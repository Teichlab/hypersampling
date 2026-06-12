#!/usr/bin/env python3
"""
tomtom_rank_plot.py — Rank scatter plot of TOMTOM motif comparison results
==========================================================================

Reads a TOMTOM results TSV (either the raw tomtom.tsv from MEME Suite or the
pipeline's tomtom_full_results.tsv) and a MEME-format motif database, then
produces a rank-vs-significance scatter plot with human-readable TF labels.

Usage:
    python tomtom_rank_plot.py tomtom_full_results.tsv motif_db.meme
    python tomtom_rank_plot.py tomtom.tsv motif_db.meme -o my_plot.pdf
    python tomtom_rank_plot.py results.tsv db.meme --n-labels 10 --q-thresh 0.01
"""

import argparse
import csv
import math
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt


# ---------------------------------------------------------------------------
# MEME database parsing
# ---------------------------------------------------------------------------

def parse_meme_names(meme_path, max_tfs=3):
    """
    Parse MOTIF lines from a MEME file and return {motif_id: human_label}.

    Each MOTIF line has the form:
        MOTIF <id> <TF1::TF2::TF3::...>

    Labels are shortened to the first `max_tfs` TF names, with a count of
    any additional names appended in parentheses.
    """
    id_to_name = {}
    with open(meme_path) as f:
        for line in f:
            if not line.startswith("MOTIF "):
                continue
            parts = line.strip().split(None, 2)
            if len(parts) < 3:
                continue
            motif_id = parts[1]
            tfs = [t.strip() for t in parts[2].split("::")]
            if len(tfs) <= max_tfs:
                label = ", ".join(tfs)
            else:
                label = ", ".join(tfs[:max_tfs]) + f" (+{len(tfs) - max_tfs})"
            id_to_name[motif_id] = label
    return id_to_name


# ---------------------------------------------------------------------------
# TOMTOM TSV parsing (handles both raw and pipeline formats)
# ---------------------------------------------------------------------------

def load_tomtom(tsv_path):
    """
    Read a TOMTOM results TSV and return a list of dicts sorted by p-value.

    Handles two formats:
      - Raw MEME Suite output (columns: Target_ID, p-value, E-value, q-value)
      - Pipeline output       (columns: target_id, p_value, e_value, q_value)
    """
    rows = []
    with open(tsv_path) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if not row:
                continue
            # Handle both column-naming conventions
            tid = row.get("target_id") or row.get("Target_ID", "")
            if not tid or tid.startswith("#"):
                continue
            try:
                pval = float(row.get("p_value") or row.get("p-value", 1))
                eval_ = float(row.get("e_value") or row.get("E-value", 1))
                qval = float(row.get("q_value") or row.get("q-value", 1))
            except (ValueError, KeyError):
                continue
            rows.append({
                "target_id": tid,
                "pvalue": pval,
                "evalue": eval_,
                "qvalue": qval,
                "neg_log10_pval": -math.log10(pval) if pval > 0 else 0,
            })

    rows.sort(key=lambda x: x["pvalue"])
    for i, r in enumerate(rows):
        r["rank"] = i + 1
    return rows


# ---------------------------------------------------------------------------
# Plotting
# ---------------------------------------------------------------------------

def make_rank_plot(rows, id_to_name, n_labels=5, q_thresh=0.05,
                   show_threshold_line=False, out_path="tomtom_rank_plot.pdf",
                   title=None, figsize=None, label_fontsize=12):
    """Produce the rank scatter plot and save to `out_path`."""

    # Resolve human-readable labels
    for r in rows:
        r["label"] = id_to_name.get(r["target_id"], r["target_id"])

    # Pick the top n_labels unique labels
    seen = set()
    label_rows = []
    for r in rows:
        if r["label"] not in seen:
            seen.add(r["label"])
            label_rows.append(r)
        if len(label_rows) >= n_labels:
            break

    # Figure
    if figsize is None:
        figsize = (5, 5)
    fig, ax = plt.subplots(figsize=figsize)

    ranks = [r["rank"] for r in rows]
    yvals = [r["neg_log10_pval"] for r in rows]

    # Gray points (non-significant)
    gray_idx = [i for i, r in enumerate(rows) if r["qvalue"] >= q_thresh]
    red_idx  = [i for i, r in enumerate(rows) if r["qvalue"] < q_thresh]

    ax.scatter([ranks[i] for i in gray_idx],
               [yvals[i] for i in gray_idx],
               c="#B0B8C4", s=12, alpha=0.4, edgecolors="none", zorder=2,
               label=f"q ≥ {q_thresh}")
    ax.scatter([ranks[i] for i in red_idx],
               [yvals[i] for i in red_idx],
               c="#DC2626", s=30, alpha=0.85, edgecolors="#7F1D1D",
               linewidths=0.4, zorder=3,
               label=f"q < {q_thresh}")

    if show_threshold_line and red_idx:
        last_sig = max(yvals[i] for i in red_idx)
        first_nonsig = min((yvals[i] for i in gray_idx), default=last_sig)
        thresh_y = 0.5 * (last_sig + first_nonsig)
        ax.axhline(thresh_y, color="#64748B", lw=0.7, ls="--", alpha=0.5, zorder=1)
        ax.text(len(rows) * 0.98, thresh_y + 0.04, f"q = {q_thresh}",
                ha="right", va="bottom", fontsize=7, color="#64748B", style="italic")

    # Annotate labels — manually stagger to avoid overlap, arrow to left edge
    if label_rows:
        y_min = min(r["neg_log10_pval"] for r in rows)
        y_max = max(r["neg_log10_pval"] for r in rows)
        x_max = max(r["rank"] for r in rows)
        y_span = y_max - y_min

        # Evenly space label y-positions across the upper portion of the plot
        n = len(label_rows)
        label_y_positions = [
            y_max - i * (y_span * 0.7) / max(n - 1, 1) for i in range(n)
        ]
        # Place labels in the right half of the plot
        label_x_pos = x_max * 0.38

        for r, text_y in zip(label_rows, label_y_positions):
            ax.annotate(
                r["label"],
                xy=(r["rank"], r["neg_log10_pval"]),
                xytext=(label_x_pos, text_y),
                fontsize=label_fontsize, color="#1E293B", fontweight="medium",
                ha="left", va="center",
                arrowprops=dict(
                    arrowstyle="-", color="#94A3B8", lw=0.5,
                    relpos=(0, 0.5),   # arrow connects at left edge of text
                    shrinkB=0,
                ),
            )

    ax.set_xlabel("Rank", fontsize=11)
    ax.set_ylabel("−log₁₀(p-value)", fontsize=11)
    if title:
        ax.set_title(title, fontsize=11, fontweight="bold", pad=10)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(labelsize=9)
    ax.legend(fontsize=8, loc="lower right", framealpha=0.8, edgecolor="#CBD5E1")

    fig.tight_layout()
    fig.savefig(out_path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out_path}")


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Rank scatter plot of TOMTOM motif comparison results",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    parser.add_argument("tomtom_tsv",
                        help="TOMTOM results TSV (raw or pipeline-filtered)")
    parser.add_argument("meme_db",
                        help="MEME-format motif database (for human-readable names)")
    parser.add_argument("-o", "--output", default="tomtom_rank_plot.pdf",
                        help="Output path (.pdf or .png) [default: tomtom_rank_plot.pdf]")
    parser.add_argument("-n", "--n-labels", type=int, default=5,
                        help="Number of top hits to label [default: 5]")
    parser.add_argument("-q", "--q-thresh", type=float, default=0.05,
                        help="FDR threshold for red highlighting [default: 0.05]")
    parser.add_argument("--show-threshold-line", action="store_true",
                        help="Draw a dashed line at the q-value threshold")
    parser.add_argument("--title", default=None,
                        help="Plot title (omit for no title)")
    parser.add_argument("--max-tfs", type=int, default=3,
                        help="Max TF names per label before truncating [default: 3]")
    parser.add_argument("--label-fontsize", type=float, default=12,
                        help="Font size for labels [default: 12]")
    parser.add_argument("--width", type=float, default=5,
                        help="Figure width in inches [default: 5]")
    parser.add_argument("--height", type=float, default=5,
                        help="Figure height in inches [default: 5]")
    args = parser.parse_args()

    id_to_name = parse_meme_names(args.meme_db, max_tfs=args.max_tfs)
    print(f"Parsed {len(id_to_name)} motif names from {args.meme_db}")

    rows = load_tomtom(args.tomtom_tsv)
    print(f"Loaded {len(rows)} TOMTOM results from {args.tomtom_tsv}")

    n_sig = sum(1 for r in rows if r["qvalue"] < args.q_thresh)
    print(f"{n_sig} hits with q < {args.q_thresh}")

    make_rank_plot(
        rows, id_to_name,
        n_labels=args.n_labels,
        q_thresh=args.q_thresh,
        show_threshold_line=args.show_threshold_line,
        out_path=args.output,
        title=args.title,
        figsize=(args.width, args.height),
        label_fontsize=args.label_fontsize,
    )


if __name__ == "__main__":
    main()
