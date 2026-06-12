#!/usr/bin/env python3
"""
Generate an interactive HTML report for ASE/ASA results using Plotly,
plus per-SNP bubble plots (PDF) showing per-donor ALT fractions across
groups at each analysis level.

Hover over any point to see the SNP ID, tested group, read counts,
alt fraction, and FDR.

Usage:
    python report_AS.py --results_dir ./results
    python report_AS.py --results_dir ./results --out AS_report.html
    python report_AS.py --results_dir ./results --skip_bubbles   # HTML only
"""

import argparse
import os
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
# Config helper (for visual scaling parameters)
# ---------------------------------------------------------------------------

def _cfg(key, default):
    return CFG[key] if CFG is not None and key in CFG else default

# Used as the lower bound of the opacity scale (not a filter — the pipeline
# pre-filters at the testing stage in 080_ase.py).
MIN_AGREE_FRAC = _cfg("ASE_MIN_AGREE_FRAC", 0.70)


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


# Kept for backward-compat but delegates to the generic version
def size_by_reads(reads, smin=4, smax=22):
    return size_by_values(reads, smin, smax)


def _sanitize_filename(snp_id):
    """Convert snp_id to a filesystem-safe string (chr3:123 → chr3_123)."""
    return snp_id.replace(":", "_")


# ---------------------------------------------------------------------------
# Individual plot builders (return list of traces)
# ---------------------------------------------------------------------------

def volcano_traces(df, modality_label, fdr_thresh, color_sig, color_ns,
                   showlegend=True, nlogfdr_cap=5):
    """Alt-fraction vs −log10(FDR), coloured by significance.

    Point size ∝ sqrt(total_reads × n_donors).
    Point opacity ∝ donor_agree_frac (mapped to [0.25, 0.85]).

    Points whose −log10(FDR) exceeds *nlogfdr_cap* are plotted at the cap
    value with an upward-pointing triangle to indicate they extend beyond
    the displayed range.  The hover text still shows the true FDR.
    """
    if len(df) == 0:
        return []

    sig = df["betabinom_fdr"] < fdr_thresh

    # Uncapped −log10(FDR) for determining which points exceed the cap
    nlog_raw = neg_log10(df["betabinom_fdr"])
    is_capped = np.asarray(nlog_raw > nlogfdr_cap)
    nlog_display = np.where(is_capped, nlogfdr_cap, nlog_raw)

    # Size: reads × donors
    composite = df["total_reads"].astype(float) * df["n_donors"].astype(float)

    # Opacity: linear map of agree_frac into [0.25, 0.85]
    agree = df["donor_agree_frac"].fillna(0.0).values
    opacities = 0.25 + 0.60 * np.clip((agree - MIN_AGREE_FRAC) /
                                       (1.0 - MIN_AGREE_FRAC), 0, 1)

    group_col = "group" if "group" in df.columns else None

    def hover(sub):
        lines = []
        for _, r in sub.iterrows():
            parts = [
                f"<b>{r['snp_id']}</b>",
                f"full ID: {r['snp_id_full']}" if pd.notna(r.get('snp_id_full')) else None,
                f"trait: {r['trait']}" if pd.notna(r.get('trait')) else None,
                f"PIP: {r['pip']:.2f}" if pd.notna(r.get('pip')) else None,
                f"gnomAD AF: {r['gnomad_af']:.2f}" if pd.notna(r.get('gnomad_af')) else None,
                f"group: {r['group']}" if group_col else None,
                f"alt frac: {r['pooled_alt_frac']:.3f}",
                f"reads: {int(r['total_reads']):,}",
                f"donors: {int(r['n_donors'])}",
                f"agree frac: {r['donor_agree_frac']:.2f}",
                f"FDR: {r['betabinom_fdr']:.2e}",
            ]
            lines.append("<br>".join(p for p in parts if p))
        return lines

    traces = []

    # Helper: emit one or two traces for a subset (uncapped circles + capped
    # triangles), sharing the same legend group so they toggle together.
    def _emit(subset, label, lggroup, rgba_fn, show_lg):
        if len(subset) == 0:
            return
        idx = subset.index
        sizes = size_by_values(composite.loc[idx])
        colors = [rgba_fn(o) for o in opacities[df.index.get_indexer(idx)]]
        capped_mask = is_capped[df.index.get_indexer(idx)]
        y_vals = nlog_display[df.index.get_indexer(idx)]

        uncapped = ~capped_mask
        # Uncapped → circles
        if uncapped.any():
            traces.append(go.Scatter(
                x=subset.loc[idx[uncapped], "pooled_alt_frac"],
                y=y_vals[uncapped],
                mode="markers",
                marker=dict(size=sizes[uncapped],
                            color=[c for c, u in zip(colors, uncapped) if u],
                            symbol="circle", line=dict(width=0)),
                hovertext=[h for h, u in zip(hover(subset), uncapped) if u],
                hoverinfo="text",
                name=label, legendgroup=lggroup, showlegend=show_lg,
            ))
        # Capped → triangles
        if capped_mask.any():
            traces.append(go.Scatter(
                x=subset.loc[idx[capped_mask], "pooled_alt_frac"],
                y=y_vals[capped_mask],
                mode="markers",
                marker=dict(size=sizes[capped_mask],
                            color=[c for c, u in zip(colors, capped_mask) if u],
                            symbol="triangle-up", line=dict(width=0.5,
                            color="rgba(0,0,0,0.3)")),
                hovertext=[h for h, u in zip(hover(subset), capped_mask) if u],
                hoverinfo="text",
                name=f"{label} (capped)", legendgroup=lggroup,
                showlegend=bool(show_lg and not uncapped.any()),
            ))

    ns = df[~sig]
    _emit(ns, "NS", "ns",
          lambda o: f"rgba(153,153,153,{o:.2f})", showlegend)

    hit = df[sig]
    _emit(hit, f"FDR<{fdr_thresh}", "sig",
          lambda o: f"rgba(214,39,40,{o:.2f})", showlegend)

    # Add a single legend entry for the capped symbol if any are capped
    if is_capped.any():
        traces.append(go.Scatter(
            x=[None], y=[None], mode="markers",
            marker=dict(size=8, color="rgba(100,100,100,0.6)",
                        symbol="triangle-up",
                        line=dict(width=0.5, color="rgba(0,0,0,0.3)")),
            name=f"−log₁₀FDR > {nlogfdr_cap}",
            legendgroup="capped", showlegend=showlegend,
        ))

    return traces


def ase_vs_asa_traces(gex_df, atac_df, snp_meta, fdr_thresh):
    """Paired scatter of alt fractions for SNPs tested in both modalities.

    Only includes SNPs that passed quality filters in BOTH modalities.
    Size  ∝ sqrt( −log10(FDR_gex) × −log10(FDR_atac) ).
    Colour:
      grey  = NS in both,  blue = sig ATAC only,
      green = sig GEX only, red = sig in both.
    """
    merge_on = ["snp_id"]
    if "group" in gex_df.columns and "group" in atac_df.columns:
        merge_on.append("group")

    m = gex_df.merge(atac_df, on=merge_on, suffixes=("_gex", "_atac"))
    if len(m) == 0:
        return [], 0, np.nan

    # Merge SNP metadata
    meta_cols = ["snp_id", "snp_id_full", "pip", "trait", "gnomad_af"]
    meta_cols = [c for c in meta_cols if c in snp_meta.columns]
    m = m.merge(snp_meta[meta_cols], on="snp_id", how="left")

    r_val = np.corrcoef(m["pooled_alt_frac_gex"],
                        m["pooled_alt_frac_atac"])[0, 1] if len(m) > 2 else np.nan

    # Significance categories
    sig_gex  = m["betabinom_fdr_gex"]  < fdr_thresh
    sig_atac = m["betabinom_fdr_atac"] < fdr_thresh

    categories = pd.Series("NS both", index=m.index)
    categories[sig_atac & ~sig_gex] = "Sig ATAC only"
    categories[sig_gex & ~sig_atac] = "Sig GEX only"
    categories[sig_gex & sig_atac]  = "Sig both"
    m["_cat"] = categories

    cat_colors = {
        "NS both":       "#999999",
        "Sig ATAC only": "#1f77b4",   # blue
        "Sig GEX only":  "#2ca02c",   # green
        "Sig both":      "#d62728",   # red
    }

    # Size: −log10(FDR_gex) × −log10(FDR_atac)
    fdr_product = (neg_log10(m["betabinom_fdr_gex"]) *
                   neg_log10(m["betabinom_fdr_atac"]))
    sizes = size_by_values(fdr_product.clip(lower=0.01), smin=5, smax=24)

    group_col = "group" if "group" in gex_df.columns else None

    def _hover(sub):
        lines = []
        for _, r in sub.iterrows():
            parts = [
                f"<b>{r['snp_id']}</b>",
                f"full ID: {r['snp_id_full']}" if pd.notna(r.get('snp_id_full')) else None,
                f"trait: {r['trait']}" if pd.notna(r.get('trait')) else None,
                f"PIP: {r['pip']:.2f}" if pd.notna(r.get('pip')) else None,
                f"gnomAD AF: {r['gnomad_af']:.2f}" if pd.notna(r.get('gnomad_af')) else None,
                f"group: {r[merge_on[-1]]}" if group_col else None,
                f"GEX alt frac: {r['pooled_alt_frac_gex']:.3f}",
                f"ATAC alt frac: {r['pooled_alt_frac_atac']:.3f}",
                f"GEX FDR: {r['betabinom_fdr_gex']:.2e}",
                f"ATAC FDR: {r['betabinom_fdr_atac']:.2e}",
                f"GEX reads: {int(r['total_reads_gex']):,}",
                f"ATAC reads: {int(r['total_reads_atac']):,}",
            ]
            lines.append("<br>".join(p for p in parts if p))
        return lines

    # One trace per category so the legend is informative
    # Draw NS first so significant points render on top
    traces = []
    for cat in ["NS both", "Sig ATAC only", "Sig GEX only", "Sig both"]:
        sub = m[m["_cat"] == cat]
        if len(sub) == 0:
            continue
        traces.append(go.Scatter(
            x=sub["pooled_alt_frac_gex"],
            y=sub["pooled_alt_frac_atac"],
            mode="markers",
            marker=dict(size=sizes[sub.index.get_indexer(sub.index)],
                        color=cat_colors[cat],
                        opacity=0.65, line=dict(width=0)),
            hovertext=_hover(sub), hoverinfo="text",
            name=cat, showlegend=True,
        ))

    return traces, len(m), r_val


# ---------------------------------------------------------------------------
# Build one level → three subplots
# ---------------------------------------------------------------------------

def build_level_figure(df, level_name, snp_meta, fdr_thresh, nlogfdr_cap=5):
    # Data is already pre-filtered at the testing stage (080_ase.py)
    gex  = df[df["modality"] == "gex"].copy()
    atac = df[df["modality"] == "atac"].copy()

    n_gex_sig  = (gex["betabinom_fdr"]  < fdr_thresh).sum() if len(gex)  else 0
    n_atac_sig = (atac["betabinom_fdr"] < fdr_thresh).sum() if len(atac) else 0

    fig = make_subplots(
        rows=1, cols=3,
        subplot_titles=[
            f"ASE / GEX<br><span style='font-size:11px'>{n_gex_sig} of {len(gex)} significant (FDR < {fdr_thresh})</span>",
            f"ASA / ATAC<br><span style='font-size:11px'>{n_atac_sig} of {len(atac)} significant (FDR < {fdr_thresh})</span>",
            "ASE vs ASA",
        ],
        horizontal_spacing=0.06,
    )

    # --- Panel 1: ASE (GEX) ---
    if len(gex) > 0:
        for t in volcano_traces(gex, "GEX", fdr_thresh,
                                "#d62728", "#999999", showlegend=True,
                                nlogfdr_cap=nlogfdr_cap):
            fig.add_trace(t, row=1, col=1)
        fig.add_hline(y=-np.log10(fdr_thresh), line_dash="dash",
                      line_color="black", opacity=0.35, row=1, col=1)
        fig.add_vline(x=0.5, line_dash="dot",
                      line_color="black", opacity=0.25, row=1, col=1)
    else:
        fig.add_annotation(text="No GEX results", xref="x", yref="y",
                           x=0.5, y=0.5, showarrow=False, row=1, col=1)

    # --- Panel 2: ASA (ATAC) ---
    if len(atac) > 0:
        for t in volcano_traces(atac, "ATAC", fdr_thresh,
                                "#d62728", "#999999", showlegend=False,
                                nlogfdr_cap=nlogfdr_cap):
            fig.add_trace(t, row=1, col=2)
        fig.add_hline(y=-np.log10(fdr_thresh), line_dash="dash",
                      line_color="black", opacity=0.35, row=1, col=2)
        fig.add_vline(x=0.5, line_dash="dot",
                      line_color="black", opacity=0.25, row=1, col=2)
    else:
        fig.add_annotation(text="No ATAC results", xref="x2", yref="y2",
                           x=0.5, y=0.5, showarrow=False, row=1, col=2)

    # --- Panel 3: ASE vs ASA (SNPs tested in both modalities) ---
    if len(gex) > 0 and len(atac) > 0:
        traces, n_paired, r_val = ase_vs_asa_traces(gex, atac, snp_meta,
                                                     fdr_thresh)
        for t in traces:
            fig.add_trace(t, row=1, col=3)
        # Horizontal reference lines at alt_frac = 0.5 on both axes
        fig.add_hline(y=0.5, line_dash="dot", line_color="black",
                      opacity=0.25, row=1, col=3)
        fig.add_vline(x=0.5, line_dash="dot", line_color="black",
                      opacity=0.25, row=1, col=3)
        r_str = f"r = {r_val:.2f}" if not np.isnan(r_val) else ""
        fig.layout.annotations[2].text = (
            f"ASE vs ASA  (n={n_paired})  {r_str}")
    else:
        fig.add_annotation(text="Need both modalities", xref="x3", yref="y3",
                           x=0.5, y=0.5, showarrow=False, row=1, col=3)

    # Axis labels and ranges
    for col in [1, 2]:
        fig.update_xaxes(title_text="Pooled alt fraction",
                         range=[0, 1], row=1, col=col)
        fig.update_yaxes(title_text="−log₁₀(BetaBinom FDR)",
                         range=[0, nlogfdr_cap + 0.4], row=1, col=col)
    fig.update_xaxes(title_text="Alt fraction (GEX)",
                     range=[0, 1], row=1, col=3)
    fig.update_yaxes(title_text="Alt fraction (ATAC)",
                     range=[0, 1], row=1, col=3)

    fig.update_layout(
        height=480, width=1500,
        title_text=f"ASE / ASA diagnostics — {level_name}",
        title_x=0.5,
        template="plotly_white",
        legend=dict(orientation="h", y=-0.18, x=0.5, xanchor="center"),
        margin=dict(t=80, b=80),
    )
    return fig


# ---------------------------------------------------------------------------
# Matplotlib PDF plots (300 dpi, no Chrome/kaleido needed)
# ---------------------------------------------------------------------------

def _mpl_volcano(df, title, fdr_thresh, nlogfdr_cap, out_path):
    """Alt-fraction volcano: x = pooled_alt_frac, y = −log10(BetaBinom FDR).

    Points whose −log10(FDR) exceeds nlogfdr_cap are plotted at the cap
    with an upward triangle marker.
    """
    if len(df) == 0:
        return
    fig, ax = plt.subplots(figsize=(5.5, 4.5))
    sig = df["betabinom_fdr"] < fdr_thresh
    nlog_raw = neg_log10(df["betabinom_fdr"])
    is_capped = nlog_raw > nlogfdr_cap
    nlog_display = np.where(is_capped, nlogfdr_cap, nlog_raw)

    ns = ~sig
    # NS uncapped
    mask = ns & ~is_capped
    if mask.any():
        ax.scatter(df.loc[mask, "pooled_alt_frac"], nlog_display[mask],
                   s=12, c="#999999", alpha=0.45, edgecolors="none",
                   marker="o", label="NS")
    # NS capped
    mask = ns & is_capped
    if mask.any():
        ax.scatter(df.loc[mask, "pooled_alt_frac"], nlog_display[mask],
                   s=18, c="#999999", alpha=0.55, edgecolors="#666666",
                   linewidth=0.5, marker="^", label=None)
    # Sig uncapped
    mask = sig & ~is_capped
    if mask.any():
        ax.scatter(df.loc[mask, "pooled_alt_frac"], nlog_display[mask],
                   s=18, c="#d62728", alpha=0.75, edgecolors="none",
                   marker="o", label=f"FDR<{fdr_thresh}")
    # Sig capped
    mask = sig & is_capped
    if mask.any():
        ax.scatter(df.loc[mask, "pooled_alt_frac"], nlog_display[mask],
                   s=24, c="#d62728", alpha=0.80, edgecolors="#8b0000",
                   linewidth=0.5, marker="^", label=None)

    # Dummy entry for capped legend
    if is_capped.any():
        ax.scatter([], [], s=18, c="grey", alpha=0.6, edgecolors="#444",
                   linewidth=0.5, marker="^",
                   label=f"$-\\log_{{10}}$FDR > {nlogfdr_cap}")

    ax.axhline(-np.log10(fdr_thresh), ls="--", c="k", alpha=0.35, lw=0.8)
    ax.axvline(0.5, ls=":", c="k", alpha=0.25, lw=0.8)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, nlogfdr_cap + 0.4)
    ax.set_xlabel("Pooled alt fraction")
    ax.set_ylabel("$-\\log_{10}$(BetaBinom FDR)")
    n_sig = int(sig.sum())
    n_total = len(df)
    ax.set_title(f"{title}\n{n_sig} of {n_total} significant (FDR < {fdr_thresh})",
                 fontsize=10)
    ax.legend(fontsize=7, loc="upper right")
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def _mpl_ase_vs_asa(gex_df, atac_df, title, fdr_thresh, out_path):
    """Paired scatter: GEX alt fraction vs ATAC alt fraction."""
    merge_on = ["snp_id"]
    if "group" in gex_df.columns and "group" in atac_df.columns:
        merge_on.append("group")

    m = gex_df.merge(atac_df, on=merge_on, suffixes=("_gex", "_atac"))
    if len(m) == 0:
        return

    sig_gex  = m["betabinom_fdr_gex"]  < fdr_thresh
    sig_atac = m["betabinom_fdr_atac"] < fdr_thresh

    cats = pd.Series("NS both", index=m.index)
    cats[sig_atac & ~sig_gex] = "Sig ATAC only"
    cats[sig_gex & ~sig_atac] = "Sig GEX only"
    cats[sig_gex & sig_atac]  = "Sig both"

    cat_colors = {
        "NS both": "#999999", "Sig ATAC only": "#1f77b4",
        "Sig GEX only": "#2ca02c", "Sig both": "#d62728",
    }

    r_val = np.corrcoef(m["pooled_alt_frac_gex"],
                        m["pooled_alt_frac_atac"])[0, 1] if len(m) > 2 else np.nan

    fig, ax = plt.subplots(figsize=(5, 4.5))
    for cat in ["NS both", "Sig ATAC only", "Sig GEX only", "Sig both"]:
        sub = m[cats == cat]
        if len(sub) == 0:
            continue
        ax.scatter(sub["pooled_alt_frac_gex"], sub["pooled_alt_frac_atac"],
                   s=14, c=cat_colors[cat], alpha=0.65, edgecolors="none",
                   label=cat)

    ax.axhline(0.5, ls=":", c="k", alpha=0.25, lw=0.8)
    ax.axvline(0.5, ls=":", c="k", alpha=0.25, lw=0.8)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_xlabel("Alt fraction (GEX)")
    ax.set_ylabel("Alt fraction (ATAC)")
    r_str = f"  r = {r_val:.2f}" if not np.isnan(r_val) else ""
    ax.set_title(f"{title}  (n={len(m)}){r_str}", fontsize=10)
    ax.legend(fontsize=7, loc="upper left")
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


# ---------------------------------------------------------------------------
# Per-SNP bubble plots  (NEW)
# ---------------------------------------------------------------------------

def _group_is_testable(group_df, min_reads, min_donors, min_agree):
    """Check if a SNP × group combination passes ASE testability pre-filters.

    Mirrors the logic in 080_ase.py:
      1. ≥ min_donors het donors with ≥ min_reads reads each.
      2. Of those qualifying donors, ≥ min_agree fraction agree in direction.
    """
    qualified = group_df[group_df["total"] >= min_reads]
    n_qualified = len(qualified)
    if n_qualified < min_donors:
        return False

    pooled_alt = qualified["alt_count"].sum()
    pooled_total = qualified["ref_count"].sum() + pooled_alt
    if pooled_total == 0:
        return False
    pooled_af = pooled_alt / pooled_total

    donor_af = qualified["alt_count"].values / qualified["total"].values
    if pooled_af >= 0.5:
        n_agree = int((donor_af >= 0.5).sum())
    else:
        n_agree = int((donor_af < 0.5).sum())

    return (n_agree / n_qualified) >= min_agree


def _mpl_bubble(groups_data, groups_order, snp_id, modality, level_name,
                out_path, min_reads_shown=None, testable_tag=False,
                min_reads_cfg=None, min_donors_cfg=None, min_agree_cfg=None):
    """Draw a per-SNP bubble plot: per-donor ALT fractions across groups.

    Parameters
    ----------
    groups_data : dict
        {group_name: DataFrame} where each DataFrame has columns
        [donor, ref_count, alt_count, total, alt_frac] for het donors.
    groups_order : list
        Ordered group names to plot.
    testable_tag : bool
        If True, mark as testable in the title and show criteria.
    """
    n_groups = len(groups_order)
    if n_groups == 0:
        return

    # Wider figure to accommodate external legend on the right
    fig_width = max(4.5, 0.9 * n_groups + 3.5)
    fig, ax = plt.subplots(figsize=(fig_width, 4.8))

    # Global min/max total for size scaling
    all_totals = np.concatenate([gd["total"].values for gd in groups_data.values()
                                  if len(gd) > 0])
    if len(all_totals) == 0:
        plt.close(fig)
        return
    min_total = int(all_totals.min())
    max_total = int(max(all_totals.max(), 1))

    def _size(total):
        return 8 + 250 * np.sqrt(total / max_total)

    # Assign consistent colour per donor across all groups
    all_donors = sorted(set(d for gd in groups_data.values()
                            for d in gd["donor"].unique()))
    cmap = plt.cm.tab10
    donor_colors = {d: cmap(i % 10) for i, d in enumerate(all_donors)}

    rng = np.random.RandomState(42)

    # Donor count per group (for x-axis labels)
    group_n = {}
    for group in groups_order:
        group_n[group] = len(groups_data[group])

    for gi, group in enumerate(groups_order):
        gd = groups_data[group]
        n = len(gd)
        if n == 0:
            continue

        # Jitter
        jitter = rng.uniform(-0.22, 0.22, n)
        x_vals = gi + jitter

        sizes = np.array([_size(t) for t in gd["total"].values])
        colors = [donor_colors[d] for d in gd["donor"].values]

        ax.scatter(x_vals, gd["alt_frac"].values, s=sizes, c=colors,
                   alpha=0.55, edgecolors=colors, linewidth=0.5, zorder=3)

        # Median line
        median_af = gd["alt_frac"].median()
        ax.plot([gi - 0.25, gi + 0.25], [median_af, median_af],
                color="black", linewidth=1.5, alpha=0.5, zorder=4)

    # Reference line at 0.5
    ax.axhline(0.5, ls="--", color="black", alpha=0.4, linewidth=0.8, zorder=1)

    ax.set_xlim(-0.5, n_groups - 0.5)
    ax.set_ylim(-0.05, 1.05)
    ax.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    ax.set_xticks(range(n_groups))

    # Full group names with donor count, always rotated 45°
    tick_labels = [f"{g} (n={group_n[g]})" for g in groups_order]
    ax.set_xticklabels(tick_labels, rotation=45, ha="right", fontsize=7.5)

    ax.set_ylabel("ALT fraction")

    # ── Title: multi-line ────────────────────────────────────────────────
    mod_label = "GEX" if modality == "gex" else "ATAC"
    tag_label = "testable" if testable_tag else "all"
    title_line1 = f"{snp_id} | {mod_label}"
    title_line2 = f"{level_name} | {tag_label}"
    if testable_tag and min_reads_cfg is not None:
        title_line3 = (f"min_reads={min_reads_cfg}  "
                       f"min_donors={min_donors_cfg}  "
                       f"min_agree={min_agree_cfg}")
        title_text = f"{title_line1}\n{title_line2}\n{title_line3}"
    else:
        title_text = f"{title_line1}\n{title_line2}"
    ax.set_title(title_text, fontsize=9, linespacing=1.3)

    # ── Size legend outside plot (right side) ────────────────────────────
    # Pick 3 representative values: min plotted, a middle value, max plotted
    legend_candidates = sorted(set([1, 2, 5, 10, 20, 50, 100, 200, 500, 1000]))
    # Filter to range [min_total, max_total]
    in_range = [v for v in legend_candidates if min_total <= v <= max_total]
    # Always include the actual min and max
    legend_vals = sorted(set([min_total] + in_range + [max_total]))
    # Trim to 3–4 well-spaced entries
    if len(legend_vals) > 4:
        legend_vals = [legend_vals[0],
                       legend_vals[len(legend_vals) // 3],
                       legend_vals[2 * len(legend_vals) // 3],
                       legend_vals[-1]]
    # Deduplicate and sort
    legend_vals = sorted(set(legend_vals))

    for v in legend_vals:
        ax.scatter([], [], s=_size(v), c="grey", alpha=0.4, edgecolors="grey",
                   linewidth=0.5, label=f"{v}")

    ax.legend(fontsize=6, loc="center left", bbox_to_anchor=(1.01, 0.5),
              framealpha=0.7, handletextpad=0.3, borderpad=0.4,
              labelspacing=0.6, title="read count", title_fontsize=6.5)

    fig.tight_layout()
    fig.savefig(out_path, dpi=300, bbox_inches="tight")
    plt.close(fig)


def generate_bubble_plots(results_dir, het_lookup):
    """Generate per-SNP bubble plots for all levels.

    Reads testability criteria from CFG (sourced from config.sh).
    """
    min_reads  = _cfg("ASE_MIN_READS", 10)
    min_donors = _cfg("ASE_MIN_DONOR", 4)
    min_agree  = _cfg("ASE_MIN_AGREE_FRAC", 0.70)

    print(f"\nBubble plot criteria (from config.sh):")
    print(f"  ASE_MIN_READS      = {min_reads}")
    print(f"  ASE_MIN_DONOR      = {min_donors}")
    print(f"  ASE_MIN_AGREE_FRAC = {min_agree}")

    pb_root = os.path.join(results_dir, "pseudobulk")
    ase_root = os.path.join(results_dir, "ase")

    if not os.path.isdir(pb_root):
        print(f"  Pseudobulk directory not found: {pb_root} — skipping bubbles")
        return

    # Discover levels from pseudobulk directories
    levels = []
    for entry in sorted(os.listdir(pb_root)):
        pb_path = os.path.join(pb_root, entry, "pseudobulk.tsv.gz")
        if os.path.isfile(pb_path):
            levels.append(entry)

    if not levels:
        print("  No pseudobulk levels found — skipping bubbles")
        return

    total_raw = 0
    total_testable = 0

    for level_name in levels:
        pb_path = os.path.join(pb_root, level_name, "pseudobulk.tsv.gz")
        pb = pd.read_csv(pb_path, sep="\t", compression="gzip")

        # Determine the group column
        standard_cols = {"donor", "snp_id", "chr", "pos", "modality",
                         "ref_count", "alt_count", "n_barcodes", "total", "alt_frac"}
        extra_cols = [c for c in pb.columns if c not in standard_cols]

        if level_name == "bulk":
            group_col = None
        elif extra_cols:
            group_col = extra_cols[0]
        else:
            group_col = None

        plot_dir = os.path.join(ase_root, level_name, "plots")
        os.makedirs(plot_dir, exist_ok=True)

        snp_ids = sorted(pb["snp_id"].unique())
        modalities = [m for m in ["gex", "atac"] if m in pb["modality"].unique()]

        n_raw = 0
        n_testable = 0

        for snp_id in snp_ids:
            het_donors = set(het_lookup.get(snp_id, []))
            if not het_donors:
                continue

            safe_snp = _sanitize_filename(snp_id)

            for mod in modalities:
                snp_mod = pb[(pb["snp_id"] == snp_id) &
                             (pb["modality"] == mod) &
                             (pb["donor"].isin(het_donors))]
                if len(snp_mod) == 0:
                    continue

                # Organise data by group
                if group_col is None:
                    groups_data = {"bulk": snp_mod}
                    groups_order = ["bulk"]
                else:
                    grps = sorted(snp_mod[group_col].dropna().unique())
                    groups_data = {g: snp_mod[snp_mod[group_col] == g]
                                   for g in grps}
                    groups_order = grps

                if not groups_order:
                    continue

                # ── Raw plot ─────────────────────────────────────────────
                raw_path = os.path.join(plot_dir, f"{safe_snp}_{mod}_raw.pdf")
                _mpl_bubble(groups_data, groups_order, snp_id, mod,
                            level_name, raw_path)
                n_raw += 1

                # ── Testable plot ────────────────────────────────────────
                testable_groups = [g for g in groups_order
                                   if _group_is_testable(groups_data[g],
                                                         min_reads, min_donors,
                                                         min_agree)]
                if testable_groups:
                    testable_data = {g: groups_data[g][groups_data[g]["total"] >= min_reads]
                                     for g in testable_groups}
                    test_path = os.path.join(plot_dir,
                                             f"{safe_snp}_{mod}_testable.pdf")
                    _mpl_bubble(testable_data, testable_groups, snp_id, mod,
                                level_name, test_path, testable_tag=True,
                                min_reads_cfg=min_reads,
                                min_donors_cfg=min_donors,
                                min_agree_cfg=min_agree)
                    n_testable += 1

        print(f"  {level_name}: {n_raw} raw, {n_testable} testable PDFs "
              f"→ {plot_dir}")
        total_raw += n_raw
        total_testable += n_testable

    print(f"Bubble plots total: {total_raw} raw, {total_testable} testable")


# ---------------------------------------------------------------------------
# Assemble full HTML report
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Interactive ASE/ASA report (Plotly) + per-SNP bubble plots.")
    parser.add_argument("--results_dir", default="./results",
                        help="Root results directory (default: ./results)")
    parser.add_argument("--fdr", type=float, default=_cfg("ASE_FDR_THRESH", 0.10),
                        help="FDR threshold for highlighting (default from config.sh)")
    parser.add_argument("--out", default=None,
                        help="Output HTML path (default: ./reports/AS_report.html)")
    parser.add_argument("--max_nlogfdr", type=float, default=5,
                        help="Cap for −log10(FDR) y-axis (default: 5)")
    parser.add_argument("--skip_bubbles", action="store_true",
                        help="Skip per-SNP bubble plot generation")
    args = parser.parse_args()

    ase_root = os.path.join(args.results_dir, "ase")
    fig_dir = "./reports"
    os.makedirs(fig_dir, exist_ok=True)
    out_path = args.out or os.path.join(fig_dir, "AS_report.html")

    if not os.path.isdir(ase_root):
        sys.exit(f"ASE results directory not found: {ase_root}")

    # Load SNP metadata
    snp_meta = pd.read_csv("./data/snps/snps.csv",
                           usecols=["snp_id", "snp_id_full", "pip", "trait", "gnomad_af"])

    # Discover levels
    levels = []
    if os.path.isfile(os.path.join(ase_root, "ase_results.tsv")):
        levels.append(("bulk", ase_root))
    for entry in sorted(os.listdir(ase_root)):
        sub = os.path.join(ase_root, entry)
        if os.path.isdir(sub) and os.path.isfile(os.path.join(sub, "ase_results.tsv")):
            levels.append((entry, sub))

    if not levels:
        sys.exit("No ASE result files found.")

    print(f"Found {len(levels)} analysis level(s): "
          f"{', '.join(l[0] for l in levels)}")

    # Build one figure per level, collect HTML divs
    divs = []
    for level_name, level_dir in levels:
        path = os.path.join(level_dir, "ase_results.tsv")
        df = pd.read_csv(path, sep="\t")
        if len(df) == 0:
            print(f"  {level_name}: empty, skipping")
            continue
        df = df.merge(snp_meta, on="snp_id", how="left")
        fig = build_level_figure(df, level_name, snp_meta, args.fdr,
                                 args.max_nlogfdr)
        divs.append(fig.to_html(full_html=False, include_plotlyjs=False))
        n_gex = (df["modality"] == "gex").sum()
        n_atac = (df["modality"] == "atac").sum()
        print(f"  {level_name}: GEX {n_gex}, ATAC {n_atac}")

    # Wrap in a single HTML page
    body = "\n<hr style='margin:30px 0'>\n".join(divs)
    html = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<title>ASE / ASA Report</title>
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
<h1>ASE / ASA Diagnostic Report</h1>
<p class="sub">Hover over points to inspect individual SNPs.
   FDR threshold = {args.fdr} | −log₁₀(FDR) capped at {args.max_nlogfdr}
   | Pre-filtered at testing stage (≥{_cfg('ASE_MIN_DONOR', 4)} donors, ≥{MIN_AGREE_FRAC:.0%} agreement)</p>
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
    for level_name, level_dir in levels:
        path = os.path.join(level_dir, "ase_results.tsv")
        df = pd.read_csv(path, sep="\t")
        if len(df) == 0:
            continue
        df = df.merge(snp_meta, on="snp_id", how="left")
        gex  = df[df["modality"] == "gex"].copy()
        atac = df[df["modality"] == "atac"].copy()

        if len(gex) > 0:
            _mpl_volcano(gex, f"ASE (GEX) — {level_name}",
                         args.fdr, args.max_nlogfdr,
                         os.path.join(pdf_dir, f"{level_name}_ASE_volcano.pdf"))
            n_pdfs += 1
        if len(atac) > 0:
            _mpl_volcano(atac, f"ASA (ATAC) — {level_name}",
                         args.fdr, args.max_nlogfdr,
                         os.path.join(pdf_dir, f"{level_name}_ASA_volcano.pdf"))
            n_pdfs += 1
        if len(gex) > 0 and len(atac) > 0:
            _mpl_ase_vs_asa(gex, atac, f"ASE vs ASA — {level_name}",
                            args.fdr,
                            os.path.join(pdf_dir, f"{level_name}_ASE_ASA_scatter.pdf"))
            n_pdfs += 1

    print(f"{n_pdfs} PDF plots written to {pdf_dir}")

    # ── Per-SNP bubble plots ─────────────────────────────────────────────────
    if not args.skip_bubbles:
        # Load genotype matrix for het donor lookup
        geno_path = os.path.join(args.results_dir, "genotype", "genotype_matrix.tsv")
        if not os.path.isfile(geno_path):
            print(f"\nGenotype matrix not found: {geno_path}")
            print("Skipping per-SNP bubble plots (need het donor information).")
        else:
            geno_df = pd.read_csv(geno_path, sep="\t")
            donor_cols = [c for c in geno_df.columns
                          if c not in ("snp_id", "chr", "pos", "ref", "alt")]
            geno_long = geno_df.melt(id_vars=["snp_id"], value_vars=donor_cols,
                                      var_name="donor", value_name="genotype")
            het_lookup = (geno_long[geno_long["genotype"] == 1]
                          .groupby("snp_id")["donor"]
                          .apply(list).to_dict())
            print(f"\nHet lookup: {len(het_lookup)} SNPs with ≥1 het donor")

            generate_bubble_plots(args.results_dir, het_lookup)
    else:
        print("\nSkipping per-SNP bubble plots (--skip_bubbles)")


if __name__ == "__main__":
    main()
