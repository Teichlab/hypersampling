#!/usr/bin/env python3
"""
plot_model_evaluation.py — Plot fine-tuning evaluation from pre-computed CSV
=============================================================================

Reads model_evaluation.csv (from evaluate_model.py) and produces four
publication-quality figures comparing matched vs cross-cell-type vs bias
model predictions. No GPU required.

Usage:
    python plot_model_evaluation.py --csv model_evaluation.csv
    python plot_model_evaluation.py --csv model_evaluation.csv --outdir ./figures

Outputs (300 DPI PDF, TrueType fonts):
    boxplot_per_snp_error.pdf    — paired box+line plot with Wilcoxon p-values
    scatter_error.pdf            — per-variant |error| matched vs bias
    scatter_panel.pdf            — 3-panel: bias → cross-CT → matched
    grouped_barplot.pdf          — matched vs mean-cross-CT vs bias per cell type
"""

import argparse
import csv
import os
import sys
from collections import Counter

import numpy as np
from scipy import stats

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
matplotlib.rcParams["ps.fonttype"] = 42
matplotlib.rcParams["font.family"] = "sans-serif"
matplotlib.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]
matplotlib.rcParams["savefig.dpi"] = 300

import matplotlib.pyplot as plt


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

def _savefig(fig, path):
    os.makedirs(os.path.dirname(path) if os.path.dirname(path) else ".", exist_ok=True)
    fig.savefig(path, dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print(f"  Saved: {path}")


def pearson_r(obs, pred):
    if len(obs) < 3:
        return np.nan
    return stats.pearsonr(obs, pred)[0]


def spearman_rho(obs, pred):
    if len(obs) < 3:
        return np.nan
    return stats.spearmanr(obs, pred)[0]


def _scatter_ax(ax, obs, pred, title, colour="#4A90D9"):
    """Observed-vs-predicted scatter on given axes."""
    ax.scatter(obs, pred, s=25, alpha=0.7, c=colour,
               edgecolors="white", linewidths=0.3, zorder=3)
    ax.axhline(0.5, color="grey", lw=0.5, ls="--", alpha=0.4)
    ax.axvline(0.5, color="grey", lw=0.5, ls="--", alpha=0.4)
    ax.plot([0, 1], [0, 1], color="grey", lw=0.5, ls=":", alpha=0.4)
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.set_aspect("equal")
    ax.set_xlabel("Observed ALT fraction (ASA)", fontsize=9)
    ax.set_ylabel("Predicted ALT fraction", fontsize=9)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)

    n = len(obs)
    if n >= 3:
        r = pearson_r(obs, pred)
        rho = spearman_rho(obs, pred)
        conc = int(np.sum((obs > 0.5) == (pred > 0.5)))
        pct = 100 * conc / n
        ax.set_title(f"{title}\nr={r:.2f}, ρ={rho:.2f}, "
                     f"{conc}/{n} ({pct:.0f}%) concordant", fontsize=9)
    else:
        ax.set_title(f"{title}\n(n={n})", fontsize=9)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(
        description="Plot model evaluation from pre-computed CSV")
    parser.add_argument("--csv", required=True,
                        help="Path to model_evaluation.csv")
    parser.add_argument("--outdir", default=None,
                        help="Output directory (default: same dir as CSV)")
    parser.add_argument("--min-n", type=int, default=4,
                        help="Minimum variants per cell type for grouped barplot")
    args = parser.parse_args()

    outdir = args.outdir or os.path.dirname(os.path.abspath(args.csv))

    # ── Load CSV ──
    with open(args.csv) as f:
        rows = list(csv.DictReader(f))
    print(f"Loaded {len(rows)} rows from {args.csv}")

    # Discover model names from columns
    all_cols = list(rows[0].keys())
    model_names = [col.replace("__pred_alt_frac", "") for col in all_cols
                   if col.endswith("__pred_alt_frac") and not col.startswith("matched")]
    ct_model_names = [m for m in model_names if m != "bias"]

    # ── Parse data ──
    data = []
    for row in rows:
        try:
            obs = float(row["observed_alt_frac"])
        except (ValueError, KeyError):
            continue
        entry = {"obs": obs, "group": row["group"],
                 "matched_model": row.get("matched_model", ""),
                 "snp_id_full": row["snp_id_full"]}
        for m in model_names:
            val = row.get(f"{m}__pred_alt_frac", "")
            entry[m] = float(val) if val else np.nan
        val = row.get("matched__pred_alt_frac", "")
        entry["matched"] = float(val) if val else np.nan
        data.append(entry)

    obs_all = np.array([d["obs"] for d in data])
    matched_pred_all = np.array([d["matched"] for d in data])
    bias_pred_all = np.array([d.get("bias", np.nan) for d in data])
    matched_mask = ~np.isnan(matched_pred_all)
    bias_mask = ~np.isnan(bias_pred_all)

    print(f"  {len(data)} variants with observed ALT fraction")

    # ── Per-SNP errors ──
    err_bias, err_matched, err_cross = [], [], []
    for d in data:
        obs = d["obs"]
        err_bias.append(abs(obs - d.get("bias", np.nan))
                        if not np.isnan(d.get("bias", np.nan)) else np.nan)
        err_matched.append(abs(obs - d["matched"])
                           if not np.isnan(d["matched"]) else np.nan)
        cross_es = [abs(obs - d[m]) for m in ct_model_names
                    if m != d["matched_model"] and not np.isnan(d.get(m, np.nan))]
        err_cross.append(np.mean(cross_es) if cross_es else np.nan)

    err_bias = np.array(err_bias)
    err_matched = np.array(err_matched)
    err_cross = np.array(err_cross)
    valid = ~(np.isnan(err_bias) | np.isnan(err_matched) | np.isnan(err_cross))
    eb, em, ec = err_bias[valid], err_matched[valid], err_cross[valid]
    n_valid = valid.sum()

    # Wilcoxon tests
    w_mb, p_mb = stats.wilcoxon(em, eb)
    w_mc, p_mc = stats.wilcoxon(em, ec)
    n_improved_bias = int((em < eb).sum())
    n_improved_cross = int((em < ec).sum())
    pct_improved_bias = 100 * n_improved_bias / n_valid
    pct_improved_cross = 100 * n_improved_cross / n_valid

    print(f"\n  Per-SNP error (n={n_valid}):")
    print(f"    Bias MAE:      {eb.mean():.4f} ± {eb.std():.4f}")
    print(f"    Cross-CT MAE:  {ec.mean():.4f} ± {ec.std():.4f}")
    print(f"    Matched MAE:   {em.mean():.4f} ± {em.std():.4f}")
    print(f"    Matched vs bias:     p={p_mb:.2e}, "
          f"{n_improved_bias}/{n_valid} ({pct_improved_bias:.0f}%) improved")
    print(f"    Matched vs cross-CT: p={p_mc:.2e}, "
          f"{n_improved_cross}/{n_valid} ({pct_improved_cross:.0f}%) improved")

    # ==================================================================
    # PLOT 1: Paired boxplot with lines
    # ==================================================================
    fig, ax = plt.subplots(figsize=(4.5, 5.5))

    positions = [0, 1, 2]
    labels = ["Tn5 bias\nmodel", "Mean cross-\ncell-type", "Matched\nmodel"]
    colours = ["#888888", "#4A90D9", "#D62839"]
    err_arrays = [eb, ec, em]

    # Paired lines (behind everything)
    for j in range(n_valid):
        trajectory = [eb[j], ec[j], em[j]]
        improved = trajectory[2] < trajectory[0]
        lc = "#2ECC71" if improved else "#E74C3C"
        ax.plot(positions, trajectory, color=lc, alpha=0.12, lw=0.7, zorder=1)

    # Boxplots + dots (no jitter)
    for i, (errs, col) in enumerate(zip(err_arrays, colours)):
        ax.boxplot([errs], positions=[i], widths=0.5,
                   patch_artist=True, showfliers=False,
                   boxprops=dict(facecolor=col, alpha=0.25, edgecolor=col),
                   whiskerprops=dict(color=col),
                   capprops=dict(color=col),
                   medianprops=dict(color=col, lw=2),
                   zorder=4)
        ax.scatter(np.full(len(errs), i), errs,
                   s=12, color=col, alpha=0.5, edgecolors="white",
                   linewidths=0.3, zorder=5)

    ax.set_xticks(positions)
    ax.set_xticklabels(labels, fontsize=9)
    ax.set_ylabel("|Observed − Predicted| ALT fraction", fontsize=10)
    for spine in ["top", "right"]:
        ax.spines[spine].set_visible(False)
    ax.set_ylim(bottom=0)

    # Significance brackets
    ymax = max(e.max() for e in err_arrays)

    def _bracket(ax, x1, x2, y, p, h=0.008):
        ax.plot([x1, x1, x2, x2], [y, y+h, y+h, y], color="black", lw=0.8)
        stars = "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "n.s."
        ax.text((x1+x2)/2, y+h+0.002, stars, ha="center", va="bottom", fontsize=9)

    _bracket(ax, 0, 2, ymax + 0.03, p_mb)
    _bracket(ax, 1, 2, ymax + 0.06, p_mc)
    ax.set_ylim(top=ymax + 0.13)

    # Title + subtitle with stats
    ax.set_title(f"Per-variant prediction error (n={n_valid})", fontsize=11)
    subtitle = (f"Paired Wilcoxon signed-rank test: "
                f"matched vs bias p={p_mb:.1e}, "
                f"matched vs cross-CT p={p_mc:.1e}\n"
                f"{n_improved_bias}/{n_valid} ({pct_improved_bias:.0f}%) variants "
                f"improved by matched model vs bias")
    fig.text(0.5, -0.02, subtitle, ha="center", va="top", fontsize=7.5,
             color="grey")

    fig.tight_layout()
    _savefig(fig, os.path.join(outdir, "boxplot_per_snp_error.pdf"))

    # ==================================================================
    # PLOT 2: Per-variant error scatter (matched vs bias)
    # ==================================================================
    both_mask = bias_mask & matched_mask
    if both_mask.sum() >= 3:
        obs_b = obs_all[both_mask]
        b_err = np.abs(obs_b - bias_pred_all[both_mask])
        m_err = np.abs(obs_b - matched_pred_all[both_mask])

        fig, ax = plt.subplots(figsize=(5, 5))
        max_val = max(b_err.max(), m_err.max()) * 1.05
        ax.scatter(b_err, m_err, s=25, alpha=0.7,
                   c="#4A90D9", edgecolors="white", linewidths=0.3, zorder=3)
        ax.plot([0, max_val], [0, max_val], "k--", lw=0.8, alpha=0.5)
        ax.set_xlim(0, max_val)
        ax.set_ylim(0, max_val)
        ax.set_aspect("equal")
        ax.set_xlabel("|Observed − Predicted|  (bias model)", fontsize=10)
        ax.set_ylabel("|Observed − Predicted|  (matched model)", fontsize=10)
        for spine in ["top", "right"]:
            ax.spines[spine].set_visible(False)

        n_imp = int((m_err < b_err).sum())
        n_tot = len(m_err)
        pct = 100 * n_imp / n_tot
        ax.set_title(f"Per-variant prediction error\n"
                     f"{n_imp}/{n_tot} ({pct:.0f}%) improved "
                     f"by matched model", fontsize=10)

        ax.fill_between([0, max_val], [0, 0], [0, max_val],
                        alpha=0.03, color="green", zorder=0)
        ax.fill_between([0, max_val], [0, max_val], [max_val, max_val],
                        alpha=0.03, color="red", zorder=0)
        ax.text(0.95, 0.05, "matched\nbetter", transform=ax.transAxes,
                ha="right", va="bottom", fontsize=8, color="#2ECC71", alpha=0.6)
        ax.text(0.05, 0.95, "bias\nbetter", transform=ax.transAxes,
                ha="left", va="top", fontsize=8, color="#D62839", alpha=0.6)
        fig.tight_layout()
        _savefig(fig, os.path.join(outdir, "scatter_error.pdf"))

    # ==================================================================
    # PLOT 3: 3-panel scatter (bias → cross-CT → matched)
    # ==================================================================

    # Find best pure cross-CT model (not matched for any variant)
    matched_models_in_csv = set(d["matched_model"] for d in data)
    pure_cross = [m for m in ct_model_names if m not in matched_models_in_csv]
    if not pure_cross:
        match_counts = Counter(d["matched_model"] for d in data)
        pure_cross = [min(ct_model_names, key=lambda m: match_counts.get(m, 0))]

    best_cross_name, best_cross_r = None, -999
    for m in pure_cross:
        pred = np.array([d[m] for d in data])
        mask = ~np.isnan(pred)
        if mask.sum() >= 3:
            r = pearson_r(obs_all[mask], pred[mask])
            if r > best_cross_r:
                best_cross_r = r
                best_cross_name = m

    panels = []
    if bias_mask.sum() >= 3:
        panels.append(("Tn5 bias model\n(no biology)", "#888888",
                       obs_all[bias_mask], bias_pred_all[bias_mask]))
    if best_cross_name:
        cross_pred = np.array([d[best_cross_name] for d in data])
        cross_mask = ~np.isnan(cross_pred)
        if cross_mask.sum() >= 3:
            panels.append((f"Cross-cell-type\n({best_cross_name})", "#4A90D9",
                           obs_all[cross_mask], cross_pred[cross_mask]))
    if matched_mask.sum() >= 3:
        panels.append(("Matched cell-type\nmodel", "#D62839",
                       obs_all[matched_mask], matched_pred_all[matched_mask]))

    if len(panels) >= 2:
        fig, axes = plt.subplots(1, len(panels),
                                 figsize=(4.5 * len(panels), 4.5))
        if len(panels) == 1:
            axes = [axes]
        for ax, (title, colour, obs_p, pred_p) in zip(axes, panels):
            _scatter_ax(ax, obs_p, pred_p, title, colour=colour)
        fig.suptitle("Fine-tuning evaluation: observed ASA vs model predictions",
                     fontsize=12, y=1.02)
        fig.tight_layout()
        _savefig(fig, os.path.join(outdir, "scatter_panel.pdf"))

    # ==================================================================
    # PLOT 4: Grouped barplot (cell types with ≥ min-n variants)
    # ==================================================================

    ct_counts = Counter(d["group"] for d in data)
    eval_cts = sorted([ct for ct, n in ct_counts.items() if n >= args.min_n],
                      key=lambda x: -ct_counts[x])

    if eval_cts:
        def get_r(model_key, asa_ct):
            subset = [d for d in data if d["group"] == asa_ct]
            obs = np.array([d["obs"] for d in subset])
            pred = np.array([d[model_key] for d in subset])
            mask = ~np.isnan(pred)
            return pearson_r(obs[mask], pred[mask]) if mask.sum() >= 3 else np.nan

        ct_stats = {}
        for ct in eval_cts:
            r_matched = get_r(ct, ct) if ct in ct_model_names else np.nan
            r_bias = get_r("bias", ct) if "bias" in model_names else np.nan
            cross_rs = [get_r(m, ct) for m in ct_model_names if m != ct]
            cross_rs = [r for r in cross_rs if not np.isnan(r)]
            ct_stats[ct] = {
                "r_matched": r_matched,
                "r_cross_mean": np.mean(cross_rs) if cross_rs else np.nan,
                "r_cross_std": np.std(cross_rs) if cross_rs else np.nan,
                "r_bias": r_bias,
            }

        fig, ax = plt.subplots(figsize=(max(4, len(eval_cts) * 2), 4.5))
        x = np.arange(len(eval_cts))
        width = 0.25

        bias_vals = [ct_stats[ct]["r_bias"] for ct in eval_cts]
        cross_vals = [ct_stats[ct]["r_cross_mean"] for ct in eval_cts]
        cross_errs = [ct_stats[ct]["r_cross_std"] for ct in eval_cts]
        matched_vals = [ct_stats[ct]["r_matched"] for ct in eval_cts]

        ax.bar(x - width, bias_vals, width, color="#888888",
               edgecolor="white", linewidth=0.5, label="Tn5 bias model")
        ax.bar(x, cross_vals, width, yerr=cross_errs, color="#4A90D9",
               edgecolor="white", linewidth=0.5, capsize=3,
               error_kw={"lw": 0.8}, label="Cross-cell-type (mean ± s.d.)")
        ax.bar(x + width, matched_vals, width, color="#D62839",
               edgecolor="white", linewidth=0.5, label="Matched cell-type model")

        # Annotate bars
        for offset, vals in [(-width, bias_vals), (0, cross_vals),
                             (width, matched_vals)]:
            for i, v in enumerate(vals):
                if not np.isnan(v):
                    ax.text(i + offset, v + 0.02, f"{v:.2f}",
                            ha="center", va="bottom", fontsize=7)

        for i, ct in enumerate(eval_cts):
            ax.text(i, -0.08, f"n={ct_counts[ct]}", ha="center",
                    fontsize=7, color="grey", transform=ax.get_xaxis_transform())

        ax.set_xticks(x)
        ax.set_xticklabels(eval_cts, rotation=30, ha="right", fontsize=9)
        ax.set_ylabel("Pearson r\n(observed vs predicted ALT fraction)", fontsize=10)
        ax.set_title("Cell-type-specific model improves allelic effect prediction",
                     fontsize=11)
        ax.axhline(0, color="black", lw=0.5)
        all_vals = [v for v in bias_vals + cross_vals + matched_vals
                    if not np.isnan(v)]
        ax.set_ylim(bottom=min(-0.15, min(all_vals) - 0.1),
                    top=max(all_vals) + 0.15)
        for spine in ["top", "right"]:
            ax.spines[spine].set_visible(False)
        ax.legend(fontsize=8, loc="upper left", frameon=False)
        fig.tight_layout()
        _savefig(fig, os.path.join(outdir, "grouped_barplot.pdf"))
    else:
        print(f"  Skipping grouped barplot: no cell types with "
              f"≥{args.min_n} variants")

    # ── Summary ──
    print(f"\n{'='*70}")
    print("Summary for paper")
    print(f"{'='*70}")
    if matched_mask.sum() >= 3:
        r_all = pearson_r(obs_all[matched_mask], matched_pred_all[matched_mask])
        rho_all = spearman_rho(obs_all[matched_mask], matched_pred_all[matched_mask])
        print(f"  Correlation (matched): r={r_all:.3f}, ρ={rho_all:.3f}, "
              f"n={int(matched_mask.sum())}")
    if bias_mask.sum() >= 3:
        print(f"  Correlation (bias):    "
              f"r={pearson_r(obs_all[bias_mask], bias_pred_all[bias_mask]):.3f}")
    if best_cross_name:
        cp = np.array([d[best_cross_name] for d in data])
        cm = ~np.isnan(cp)
        print(f"  Correlation (best cross-CT, {best_cross_name}): "
              f"r={pearson_r(obs_all[cm], cp[cm]):.3f}")
    print(f"  MAE: bias={eb.mean():.4f}, cross-CT={ec.mean():.4f}, "
          f"matched={em.mean():.4f}")
    print(f"  Wilcoxon matched vs bias:     p={p_mb:.2e} "
          f"({n_improved_bias}/{n_valid} improved)")
    print(f"  Wilcoxon matched vs cross-CT: p={p_mc:.2e} "
          f"({n_improved_cross}/{n_valid} improved)")
    print(f"\nAll plots saved to: {outdir}")


if __name__ == "__main__":
    main()
