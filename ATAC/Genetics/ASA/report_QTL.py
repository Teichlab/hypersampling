#!/usr/bin/env python3
"""
Generate an interactive HTML report for eQTL and caQTL results using Plotly.

Hover over any point to see the SNP ID, gene/peak, effect size, and FDR.

Usage:
    python report_QTL.py --results_dir ./results
    python report_QTL.py --results_dir ./results --out QTL_report.html
"""

import argparse
import os
import subprocess
import sys
import numpy as np
import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

try:
    from pipeline_config import CFG
except ImportError:
    CFG = None


# ---------------------------------------------------------------------------
# Config helper
# ---------------------------------------------------------------------------

def _cfg(key, default):
    return CFG[key] if CFG is not None and key in CFG else default


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def neg_log10(x, cap=None):
    vals = -np.log10(np.clip(x, 1e-300, 1))
    if cap is not None:
        vals = np.clip(vals, 0, cap)
    return vals


def size_by_values(vals, smin=4, smax=22):
    """Map arbitrary positive values to marker sizes (sqrt-scaled)."""
    r = np.sqrt(np.asarray(vals, dtype=float))
    lo, hi = r.min(), r.max()
    if hi == lo:
        return np.full(len(r), (smin + smax) / 2)
    return smin + (smax - smin) * (r - lo) / (hi - lo)


def _snp_hover(r, extra_parts=None):
    """Build a hover string for one result row."""
    parts = [
        f"<b>{r['snp_id']}</b>",
        f"full ID: {r.get('snp_id_full')}" if pd.notna(r.get('snp_id_full')) else None,
        f"trait: {r.get('trait')}" if pd.notna(r.get('trait')) else None,
        f"PIP: {r['pip']:.2f}" if pd.notna(r.get('pip')) else None,
        f"gnomAD AF: {r['gnomad_af']:.2f}" if pd.notna(r.get('gnomad_af')) else None,
        f"group: {r['group']}" if pd.notna(r.get('group')) else None,
    ]
    if extra_parts:
        parts.extend(extra_parts)
    return "<br>".join(p for p in parts if p)


# ---------------------------------------------------------------------------
# Panel 1 / 2: volcano plot  (beta vs −log10 FDR)
# ---------------------------------------------------------------------------

def qtl_volcano_traces(df, label, fdr_thresh, color_sig, color_ns,
                       id_col, showlegend=True, nlogfdr_cap=5):
    """
    Beta (effect size) vs −log10(FDR).

    id_col: 'gene' for eQTL, 'peak_id' for caQTL.
    Point size ∝ n_donors (proxy for confidence / precision).
    """
    if len(df) == 0:
        return []

    sig = df["linreg_fdr"] < fdr_thresh
    sizes = size_by_values(df["n_donors"].astype(float), smin=5, smax=22)

    def hover(sub):
        lines = []
        for _, r in sub.iterrows():
            extra = [
                f"{id_col}: {r[id_col]}",
                f"source: {r['source']}" if "source" in r.index else None,
                f"β = {r['beta']:.3f} ± {r['se']:.3f}",
                f"r² = {r['r_squared']:.3f}",
                f"donors: {int(r['n_donors'])} "
                f"({int(r['n_hom_ref'])}/{int(r['n_het'])}/{int(r['n_hom_alt'])})",
                f"FDR: {r['linreg_fdr']:.2e}",
            ]
            lines.append(_snp_hover(r, extra))
        return lines

    traces = []

    ns = df[~sig]
    if len(ns) > 0:
        traces.append(go.Scatter(
            x=ns["beta"],
            y=neg_log10(ns["linreg_fdr"], cap=nlogfdr_cap),
            mode="markers",
            marker=dict(size=sizes[df.index.get_indexer(ns.index)],
                        color=color_ns, opacity=0.45, line=dict(width=0)),
            hovertext=hover(ns), hoverinfo="text",
            name="NS", legendgroup="ns", showlegend=showlegend,
        ))

    hit = df[sig]
    if len(hit) > 0:
        traces.append(go.Scatter(
            x=hit["beta"],
            y=neg_log10(hit["linreg_fdr"], cap=nlogfdr_cap),
            mode="markers",
            marker=dict(size=sizes[df.index.get_indexer(hit.index)],
                        color=color_sig, opacity=0.75, line=dict(width=0)),
            hovertext=hover(hit), hoverinfo="text",
            name=f"FDR<{fdr_thresh}", legendgroup="sig", showlegend=showlegend,
        ))

    return traces


# ---------------------------------------------------------------------------
# Panel 3: combined eQTL vs caQTL effect sizes
# ---------------------------------------------------------------------------

def combined_traces(eqtl_df, caqtl_df, fdr_thresh):
    """
    Paired scatter: eQTL beta (x) vs caQTL beta (y) for SNPs tested in
    both modalities.

    When a SNP has multiple eQTL or caQTL results in a group, the most
    significant (lowest FDR) is used for the merge.

    Size  ∝ sqrt(−log10(FDR_eqtl) × −log10(FDR_caqtl)).
    Colour by significance category.
    """
    merge_on = ["snp_id"]
    if "group" in eqtl_df.columns and "group" in caqtl_df.columns:
        merge_on.append("group")

    # Keep the most significant result per SNP (per group) in each modality
    e_best = (eqtl_df.sort_values("linreg_fdr")
              .drop_duplicates(subset=merge_on, keep="first")
              .copy())
    c_best = (caqtl_df.sort_values("linreg_fdr")
              .drop_duplicates(subset=merge_on, keep="first")
              .copy())

    m = e_best.merge(c_best, on=merge_on, suffixes=("_eqtl", "_caqtl"))
    if len(m) == 0:
        return [], 0, np.nan

    r_val = (np.corrcoef(m["beta_eqtl"], m["beta_caqtl"])[0, 1]
             if len(m) > 2 else np.nan)

    # Significance categories
    sig_e = m["linreg_fdr_eqtl"] < fdr_thresh
    sig_c = m["linreg_fdr_caqtl"] < fdr_thresh

    cats = pd.Series("NS both", index=m.index)
    cats[sig_c & ~sig_e] = "Sig caQTL only"
    cats[sig_e & ~sig_c] = "Sig eQTL only"
    cats[sig_e & sig_c]  = "Sig both"
    m["_cat"] = cats

    cat_colors = {
        "NS both":        "#999999",
        "Sig caQTL only": "#1f77b4",   # blue
        "Sig eQTL only":  "#2ca02c",   # green
        "Sig both":       "#d62728",   # red
    }

    # Size: product of −log10 FDR
    fdr_product = (neg_log10(m["linreg_fdr_eqtl"]) *
                   neg_log10(m["linreg_fdr_caqtl"]))
    sizes = size_by_values(fdr_product.clip(lower=0.01), smin=5, smax=24)

    group_col = "group" if "group" in merge_on else None

    def _hover(sub):
        lines = []
        for _, r in sub.iterrows():
            parts = [
                f"<b>{r['snp_id']}</b>",
                f"group: {r['group']}" if group_col else None,
                f"eQTL gene: {r.get('gene', '?')}",
                f"caQTL peak: {r.get('peak_id', '?')}",
                f"eQTL β = {r['beta_eqtl']:.3f}, FDR = {r['linreg_fdr_eqtl']:.2e}",
                f"caQTL β = {r['beta_caqtl']:.3f}, FDR = {r['linreg_fdr_caqtl']:.2e}",
            ]
            # Add trait if present (from either side)
            for tc in ["trait_eqtl", "trait_caqtl", "trait"]:
                if tc in r.index and pd.notna(r.get(tc)):
                    parts.insert(1, f"trait: {r[tc]}")
                    break
            lines.append("<br>".join(p for p in parts if p))
        return lines

    # One trace per category (NS first so sig renders on top)
    traces = []
    for cat in ["NS both", "Sig caQTL only", "Sig eQTL only", "Sig both"]:
        sub = m[m["_cat"] == cat]
        if len(sub) == 0:
            continue
        traces.append(go.Scatter(
            x=sub["beta_eqtl"],
            y=sub["beta_caqtl"],
            mode="markers",
            marker=dict(size=sizes[m.index.get_indexer(sub.index)],
                        color=cat_colors[cat],
                        opacity=0.65, line=dict(width=0)),
            hovertext=_hover(sub), hoverinfo="text",
            name=cat, showlegend=True,
        ))

    return traces, len(m), r_val


# ---------------------------------------------------------------------------
# Build one level → three subplots
# ---------------------------------------------------------------------------

def build_level_figure(eqtl_df, caqtl_df, level_name, fdr_thresh,
                       nlogfdr_cap=5):
    n_eqtl = len(eqtl_df)
    n_caqtl = len(caqtl_df)
    n_eqtl_sig = (eqtl_df["linreg_fdr"] < fdr_thresh).sum() if n_eqtl else 0
    n_caqtl_sig = (caqtl_df["linreg_fdr"] < fdr_thresh).sum() if n_caqtl else 0

    fig = make_subplots(
        rows=1, cols=3,
        subplot_titles=[
            f"eQTL  (n={n_eqtl}, sig={n_eqtl_sig})",
            f"caQTL  (n={n_caqtl}, sig={n_caqtl_sig})",
            "eQTL vs caQTL",
        ],
        horizontal_spacing=0.06,
    )

    # --- Panel 1: eQTL ---
    if n_eqtl > 0:
        for t in qtl_volcano_traces(eqtl_df, "eQTL", fdr_thresh,
                                    "#2ca02c", "#999999", "gene",
                                    showlegend=True, nlogfdr_cap=nlogfdr_cap):
            fig.add_trace(t, row=1, col=1)
        fig.add_hline(y=-np.log10(fdr_thresh), line_dash="dash",
                      line_color="black", opacity=0.35, row=1, col=1)
        fig.add_vline(x=0, line_dash="dot",
                      line_color="black", opacity=0.25, row=1, col=1)
    else:
        fig.add_annotation(text="No eQTL results", xref="x", yref="y",
                           x=0, y=0.5, showarrow=False, row=1, col=1)

    # --- Panel 2: caQTL ---
    if n_caqtl > 0:
        for t in qtl_volcano_traces(caqtl_df, "caQTL", fdr_thresh,
                                    "#1f77b4", "#999999", "peak_id",
                                    showlegend=False, nlogfdr_cap=nlogfdr_cap):
            fig.add_trace(t, row=1, col=2)
        fig.add_hline(y=-np.log10(fdr_thresh), line_dash="dash",
                      line_color="black", opacity=0.35, row=1, col=2)
        fig.add_vline(x=0, line_dash="dot",
                      line_color="black", opacity=0.25, row=1, col=2)
    else:
        fig.add_annotation(text="No caQTL results", xref="x2", yref="y2",
                           x=0, y=0.5, showarrow=False, row=1, col=2)

    # --- Panel 3: combined ---
    if n_eqtl > 0 and n_caqtl > 0:
        traces, n_paired, r_val = combined_traces(eqtl_df, caqtl_df,
                                                   fdr_thresh)
        for t in traces:
            fig.add_trace(t, row=1, col=3)
        fig.add_hline(y=0, line_dash="dash", line_color="black",
                      opacity=0.25, row=1, col=3)
        fig.add_vline(x=0, line_dash="dash", line_color="black",
                      opacity=0.25, row=1, col=3)
        r_str = f"r = {r_val:.2f}" if not np.isnan(r_val) else ""
        fig.layout.annotations[2].text = (
            f"eQTL vs caQTL  (n={n_paired})  {r_str}")
    else:
        fig.add_annotation(text="Need both modalities", xref="x3", yref="y3",
                           x=0, y=0.5, showarrow=False, row=1, col=3)

    # Axis labels
    for col in [1, 2]:
        fig.update_xaxes(title_text="β (effect size)", row=1, col=col)
        fig.update_yaxes(title_text="−log₁₀(FDR)",
                         range=[0, nlogfdr_cap], row=1, col=col)
    fig.update_xaxes(title_text="β eQTL", row=1, col=3)
    fig.update_yaxes(title_text="β caQTL", row=1, col=3)

    fig.update_layout(
        height=480, width=1500,
        title_text=f"QTL diagnostics — {level_name}",
        title_x=0.5,
        template="plotly_white",
        legend=dict(orientation="h", y=-0.18, x=0.5, xanchor="center"),
        margin=dict(t=80, b=80),
    )
    return fig


# ---------------------------------------------------------------------------
# Matplotlib PDF plots (300 dpi, no Chrome/kaleido needed)
# ---------------------------------------------------------------------------

def _mpl_qtl_volcano(df, title, fdr_thresh, nlogfdr_cap, color_sig, out_path):
    """Beta (effect size) vs −log10(FDR) volcano."""
    if len(df) == 0:
        return
    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    sig = df["linreg_fdr"] < fdr_thresh
    nlog = neg_log10(df["linreg_fdr"], cap=nlogfdr_cap)

    ns = ~sig
    if ns.any():
        ax.scatter(df.loc[ns, "beta"], nlog[ns],
                   s=12, c="#999999", alpha=0.45, edgecolors="none", label="NS")
    if sig.any():
        ax.scatter(df.loc[sig, "beta"], nlog[sig],
                   s=18, c=color_sig, alpha=0.75, edgecolors="none",
                   label=f"FDR<{fdr_thresh}")

    ax.axhline(-np.log10(fdr_thresh), ls="--", c="k", alpha=0.35, lw=0.8)
    ax.axvline(0, ls=":", c="k", alpha=0.25, lw=0.8)
    ax.set_ylim(0, nlogfdr_cap)
    ax.set_xlabel("β (effect size)")
    ax.set_ylabel("$-\\log_{10}$(FDR)")
    ax.set_title(title, fontsize=10)
    ax.legend(fontsize=8, loc="upper right")
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def _mpl_eqtl_vs_caqtl(eqtl_df, caqtl_df, title, fdr_thresh, out_path):
    """Paired scatter: eQTL beta vs caQTL beta."""
    merge_on = ["snp_id"]
    if "group" in eqtl_df.columns and "group" in caqtl_df.columns:
        merge_on.append("group")

    e_best = (eqtl_df.sort_values("linreg_fdr")
              .drop_duplicates(subset=merge_on, keep="first"))
    c_best = (caqtl_df.sort_values("linreg_fdr")
              .drop_duplicates(subset=merge_on, keep="first"))

    m = e_best.merge(c_best, on=merge_on, suffixes=("_eqtl", "_caqtl"))
    if len(m) == 0:
        return

    sig_e = m["linreg_fdr_eqtl"] < fdr_thresh
    sig_c = m["linreg_fdr_caqtl"] < fdr_thresh

    cats = pd.Series("NS both", index=m.index)
    cats[sig_c & ~sig_e] = "Sig caQTL only"
    cats[sig_e & ~sig_c] = "Sig eQTL only"
    cats[sig_e & sig_c]  = "Sig both"

    cat_colors = {
        "NS both": "#999999", "Sig caQTL only": "#1f77b4",
        "Sig eQTL only": "#2ca02c", "Sig both": "#d62728",
    }

    r_val = (np.corrcoef(m["beta_eqtl"], m["beta_caqtl"])[0, 1]
             if len(m) > 2 else np.nan)

    fig, ax = plt.subplots(figsize=(5, 4.5))
    for cat in ["NS both", "Sig caQTL only", "Sig eQTL only", "Sig both"]:
        sub = m[cats == cat]
        if len(sub) == 0:
            continue
        ax.scatter(sub["beta_eqtl"], sub["beta_caqtl"],
                   s=14, c=cat_colors[cat], alpha=0.65, edgecolors="none",
                   label=cat)

    ax.axhline(0, ls="--", c="k", alpha=0.25, lw=0.8)
    ax.axvline(0, ls="--", c="k", alpha=0.25, lw=0.8)
    ax.set_xlabel("β eQTL")
    ax.set_ylabel("β caQTL")
    r_str = f"  r = {r_val:.2f}" if not np.isnan(r_val) else ""
    ax.set_title(f"{title}  (n={len(m)}){r_str}", fontsize=10)
    ax.legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Level discovery
# ---------------------------------------------------------------------------

def discover_levels(root, filename):
    """
    Find analysis levels that have a result file.

    Looks for:
      root/<filename>                   → ("bulk", root)
      root/bulk/<filename>              → ("bulk", root/bulk)
      root/<level_name>/<filename>      → (level_name, root/level_name)
    """
    levels = []
    # Check for file directly in root (older layout)
    if os.path.isfile(os.path.join(root, filename)):
        levels.append(("bulk", root))
    for entry in sorted(os.listdir(root)):
        sub = os.path.join(root, entry)
        if os.path.isdir(sub) and os.path.isfile(os.path.join(sub, filename)):
            levels.append((entry, sub))
    return levels


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Interactive eQTL / caQTL report (Plotly).")
    parser.add_argument("--results_dir", default="./results",
                        help="Root results directory (default: ./results)")
    parser.add_argument("--fdr", type=float, default=_cfg("QTL_FDR_THRESH", 0.10),
                        help="FDR threshold for highlighting (default from config.sh)")
    parser.add_argument("--out", default=None,
                        help="Output HTML path (default: ./reports/QTL_report.html)")
    parser.add_argument("--max_nlogfdr", type=float, default=5,
                        help="Cap for −log10(FDR) y-axis (default: 5)")
    parser.add_argument("--no-boxplots", action="store_true",
                        help="Skip eQTL boxplot generation (HTML report only)")
    args = parser.parse_args()

    eqtl_root = os.path.join(args.results_dir, "eqtl")
    caqtl_root = os.path.join(args.results_dir, "caqtl")
    fig_dir = "./reports"
    os.makedirs(fig_dir, exist_ok=True)
    out_path = args.out or os.path.join(fig_dir, "QTL_report.html")

    # Discover levels from both result sets
    eqtl_levels = {}
    caqtl_levels = {}
    if os.path.isdir(eqtl_root):
        eqtl_levels = dict(discover_levels(eqtl_root, "eQTL_results.tsv"))
    if os.path.isdir(caqtl_root):
        caqtl_levels = dict(discover_levels(caqtl_root, "caQTL_results.tsv"))

    all_level_names = sorted(set(eqtl_levels) | set(caqtl_levels),
                             key=lambda x: (x != "bulk", x))

    if not all_level_names:
        sys.exit("No QTL result files found.")

    print(f"Found {len(all_level_names)} analysis level(s): "
          f"{', '.join(all_level_names)}")

    # Build one figure per level; collect significant hits for boxplots
    divs = []
    sig_eqtl_frames = []
    sig_caqtl_frames = []
    for level_name in all_level_names:
        # Load eQTL
        eqtl_df = pd.DataFrame()
        if level_name in eqtl_levels:
            path = os.path.join(eqtl_levels[level_name], "eQTL_results.tsv")
            eqtl_df = pd.read_csv(path, sep="\t")
            # Drop rows with NaN FDR (shouldn't happen, but be safe)
            eqtl_df = eqtl_df.dropna(subset=["linreg_fdr"])

        # Load caQTL
        caqtl_df = pd.DataFrame()
        if level_name in caqtl_levels:
            path = os.path.join(caqtl_levels[level_name], "caQTL_results.tsv")
            caqtl_df = pd.read_csv(path, sep="\t")
            caqtl_df = caqtl_df.dropna(subset=["linreg_fdr"])

        if len(eqtl_df) == 0 and len(caqtl_df) == 0:
            print(f"  {level_name}: empty, skipping")
            continue

        fig = build_level_figure(eqtl_df, caqtl_df, level_name, args.fdr,
                                 args.max_nlogfdr)
        divs.append(fig.to_html(full_html=False, include_plotlyjs=False))

        n_e = len(eqtl_df)
        n_c = len(caqtl_df)
        n_e_sig = (eqtl_df["linreg_fdr"] < args.fdr).sum() if n_e else 0
        n_c_sig = (caqtl_df["linreg_fdr"] < args.fdr).sum() if n_c else 0
        print(f"  {level_name}: {n_e} eQTL ({n_e_sig} sig), "
              f"{n_c} caQTL ({n_c_sig} sig)")

        # Collect significant eQTL hits for boxplot generation
        if n_e_sig > 0:
            sig = eqtl_df[eqtl_df["linreg_fdr"] < args.fdr].copy()
            if "level" not in sig.columns:
                sig["level"] = level_name
            sig_eqtl_frames.append(
                sig[["snp_id", "gene", "level", "group"]].drop_duplicates()
            )

        # Collect significant caQTL hits for boxplot generation
        if n_c_sig > 0:
            sig = caqtl_df[caqtl_df["linreg_fdr"] < args.fdr].copy()
            if "level" not in sig.columns:
                sig["level"] = level_name
            sig_caqtl_frames.append(
                sig[["snp_id", "peak_id", "level", "group"]].drop_duplicates()
            )

    # Wrap in a single HTML page
    body = "\n<hr style='margin:30px 0'>\n".join(divs)
    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>eQTL / caQTL Report</title>
<script src="https://cdn.plot.ly/plotly-2.35.0.min.js"></script>
<style>
  body {{ font-family: system-ui, -apple-system, sans-serif;
         max-width: 1560px; margin: 0 auto; padding: 20px; }}
  h1 {{ text-align: center; margin-bottom: 4px; }}
  p.sub {{ text-align: center; color: #666; margin-top: 0; }}
  hr {{ border: none; border-top: 1px solid #ddd; }}
</style>
</head>
<body>
<h1>eQTL / caQTL Diagnostic Report</h1>
<p class="sub">Hover over points to inspect individual tests.
   FDR threshold = {args.fdr} | −log₁₀(FDR) capped at {args.max_nlogfdr}
   | Point size ∝ n_donors (volcano) or −log₁₀ FDR product (combined)</p>
<hr>
{body}
</body>
</html>"""

    os.makedirs(os.path.dirname(os.path.abspath(out_path)), exist_ok=True)
    with open(out_path, "w") as f:
        f.write(html)
    print(f"\nReport written to {out_path}")

    # ── Matplotlib PDF plots (300 dpi) ───────────────────────────────────────
    pdf_dir = os.path.join(fig_dir, "pdfs")
    os.makedirs(pdf_dir, exist_ok=True)
    n_pdfs = 0
    for level_name in all_level_names:
        eqtl_df = pd.DataFrame()
        if level_name in eqtl_levels:
            path = os.path.join(eqtl_levels[level_name], "eQTL_results.tsv")
            eqtl_df = pd.read_csv(path, sep="\t").dropna(subset=["linreg_fdr"])
        caqtl_df = pd.DataFrame()
        if level_name in caqtl_levels:
            path = os.path.join(caqtl_levels[level_name], "caQTL_results.tsv")
            caqtl_df = pd.read_csv(path, sep="\t").dropna(subset=["linreg_fdr"])

        if len(eqtl_df) > 0:
            _mpl_qtl_volcano(eqtl_df, f"eQTL — {level_name}",
                             args.fdr, args.max_nlogfdr, "#2ca02c",
                             os.path.join(pdf_dir, f"{level_name}_eQTL_volcano.pdf"))
            n_pdfs += 1
        if len(caqtl_df) > 0:
            _mpl_qtl_volcano(caqtl_df, f"caQTL — {level_name}",
                             args.fdr, args.max_nlogfdr, "#1f77b4",
                             os.path.join(pdf_dir, f"{level_name}_caQTL_volcano.pdf"))
            n_pdfs += 1
        if len(eqtl_df) > 0 and len(caqtl_df) > 0:
            _mpl_eqtl_vs_caqtl(eqtl_df, caqtl_df,
                                f"eQTL vs caQTL — {level_name}",
                                args.fdr,
                                os.path.join(pdf_dir, f"{level_name}_eQTL_caQTL_scatter.pdf"))
            n_pdfs += 1

    print(f"{n_pdfs} PDF plots written to {pdf_dir}")

    # ── Generate boxplots for significant hits ─────────────────────────────
    if args.no_boxplots:
        print("Boxplot generation skipped (--no-boxplots)")
    else:
        script_dir = os.path.dirname(os.path.abspath(__file__))

        # eQTL boxplots
        if sig_eqtl_frames:
            sig_df = pd.concat(sig_eqtl_frames, ignore_index=True).drop_duplicates()
            sig_csv = os.path.join(fig_dir, "sig_eqtl_hits.csv")
            sig_df.to_csv(sig_csv, index=False)
            print(f"\n{len(sig_df)} significant eQTL hits → {sig_csv}")

            script = os.path.join(script_dir, "plot_eQTL.py")
            if not os.path.exists(script):
                print(f"  WARNING: {script} not found, skipping eQTL boxplots")
            else:
                print("Generating eQTL boxplots...")
                subprocess.run([sys.executable, script, "--csv", sig_csv],
                               check=True)
        else:
            print("\nNo significant eQTL hits — no eQTL boxplots to generate.")

        # caQTL boxplots
        if sig_caqtl_frames:
            sig_df = pd.concat(sig_caqtl_frames, ignore_index=True).drop_duplicates()
            sig_csv = os.path.join(fig_dir, "sig_caqtl_hits.csv")
            sig_df.to_csv(sig_csv, index=False)
            print(f"\n{len(sig_df)} significant caQTL hits → {sig_csv}")

            script = os.path.join(script_dir, "plot_caQTL.py")
            if not os.path.exists(script):
                print(f"  WARNING: {script} not found, skipping caQTL boxplots")
            else:
                print("Generating caQTL boxplots...")
                subprocess.run([sys.executable, script, "--csv", sig_csv],
                               check=True)
        else:
            print("\nNo significant caQTL hits — no caQTL boxplots to generate.")


if __name__ == "__main__":
    main()
