#!/usr/bin/env python
"""group_summary_labeled.py — replot v1_cellstate group_summary with:
  - y-axis label ("min(DE z-MAD, GWAS z-MAD), mean ± 95% CI")
  - x-tick label color-coded by parent cell_type (18 categories)
  - bold x-tick labels for visibility
  - cell_states sorted by mean (descending) → ranking view
  - cell_type legend below the plot

Data source = results/scores_v1_cellstate/EFO_<id>_max_gwas_scores.tsv.gz
inner min cols: 'min(DE_<cs>__score__zscore_mad,<score_key>__zscore_mad)'
filter: <score_key>__zscore_mad > 2  (Z_FILTER=2.0, snp2cell paper convention)
"""
from __future__ import annotations

import os
import re
from pathlib import Path

import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np
import pandas as pd

ROOT = Path(os.environ.get(
    "SNP2CELL_DATA_ROOT",
    str(Path.home() / "Desktop/project/hypersampling/snp2cell"),
))
SCORES_DIR = ROOT / "results" / "scores_v1_cellstate"
HIER_PATH = ROOT / "inputs" / "cell_hierarchy.tsv"
OUT_DIR = ROOT / "figures" / "v1_cellstate_labeled"
OUT_DIR.mkdir(parents=True, exist_ok=True)

EFO_LABELS = {
    "EFO_0000275": "Atrial fibrillation",
    "EFO_0001645": "Coronary artery disease",
    "EFO_0000266": "Aortic valve stenosis",
}
AGG = "max"
Z_FILTER = 2.0  # snp2cell paper convention (was 5.0; switched 2026-05-28 for paper-method alignment)


def build_cs_to_ct() -> dict[str, str]:
    h = pd.read_csv(HIER_PATH, sep="\t")
    return dict(zip(h["cell_state"], h["cell_type"]))


def cs_from_col(c: str) -> str | None:
    m = re.match(r"^min\(DE_(.+?)__score__zscore_mad,.*__zscore_mad\)$", c)
    return m.group(1) if m else None


def compute_per_cs_stats(df: pd.DataFrame, score_key: str) -> pd.DataFrame:
    """Mean + 95% CI per cell_state inner-min column, after z>5 filter on GWAS col."""
    gwas_col = f"{score_key}__zscore_mad"
    if gwas_col not in df.columns:
        raise KeyError(f"GWAS col not found: {gwas_col}")

    mask = df[gwas_col] > Z_FILTER
    sub = df.loc[mask]

    inner_cols = [c for c in df.columns
                  if re.match(rf"^min\(DE_.+?__score__zscore_mad,{re.escape(score_key)}__zscore_mad\)$", c)]
    if not inner_cols:
        raise RuntimeError(f"No inner min cols for {score_key}")

    rows = []
    for c in inner_cols:
        vals = sub[c].dropna().values
        if vals.size < 2:
            continue
        m = float(np.mean(vals))
        se = float(np.std(vals, ddof=1) / np.sqrt(vals.size))
        ci = 1.96 * se
        cs = cs_from_col(c)
        rows.append({"cell_state": cs, "mean": m, "ci": ci, "n": vals.size})
    return pd.DataFrame(rows)


def plot_one_efo(efo_id: str, agg: str, cs_to_ct: dict[str, str]) -> Path:
    score_key = f"{efo_id}_{agg}"
    p = SCORES_DIR / f"{efo_id}_{agg}_gwas_scores.tsv.gz"
    print(f"[{efo_id}] load {p.name} ...")
    df = pd.read_csv(p, sep="\t", index_col=0)
    print(f"  cols={len(df.columns)} rows={len(df)}")

    stats = compute_per_cs_stats(df, score_key)
    stats["cell_type"] = stats["cell_state"].map(cs_to_ct)
    missing = stats[stats["cell_type"].isna()]
    if len(missing):
        print(f"  WARN unmatched cell_states: {missing['cell_state'].tolist()}")
        stats["cell_type"] = stats["cell_type"].fillna("Other")
    stats = stats.sort_values("mean", ascending=False).reset_index(drop=True)
    print(f"  cell_states plotted: {len(stats)}, mean range = {stats['mean'].min():.2f} -- {stats['mean'].max():.2f}")

    # color map: 18 cell_types -> tab20
    cts = sorted(stats["cell_type"].unique())
    cmap = plt.get_cmap("tab20")
    ct_color = {ct: cmap(i % 20) for i, ct in enumerate(cts)}
    bar_colors = [ct_color[ct] for ct in stats["cell_type"]]

    fig, ax = plt.subplots(figsize=(max(20, len(stats) * 0.36), 7.2))
    x = np.arange(len(stats))
    ax.bar(x, stats["mean"], yerr=stats["ci"], color=bar_colors,
           edgecolor="black", linewidth=0.4,
           error_kw=dict(ecolor="black", lw=0.6, capsize=2))
    ax.set_xticks(x)
    ax.set_xticklabels(stats["cell_state"], rotation=60, ha="right",
                       rotation_mode="anchor", fontsize=9, fontweight="bold")
    # color x-tick labels by parent cell_type
    for tick, ct in zip(ax.get_xticklabels(), stats["cell_type"]):
        tick.set_color(ct_color[ct])

    ax.set_ylabel(
        r"$\mathrm{min}(\mathrm{DE}_{cs}~z\text{-}\mathrm{MAD},~\mathrm{GWAS}~z\text{-}\mathrm{MAD})$"
        "\nmean ± 95% CI",
        fontsize=11)
    ax.set_xlabel("Cell state (sorted by mean, descending; color = parent cell_type)",
                  fontsize=11, fontweight="bold")
    ax.set_title(f"{EFO_LABELS[efo_id]} ({efo_id} × {agg}) — cell-state ranking",
                 fontsize=13, fontweight="bold")
    ax.margins(x=0.005)

    # legend (cell_type -> color) — placed outside axes on the right to avoid bar overlap
    handles = [mpatches.Patch(color=ct_color[ct], label=ct) for ct in cts]
    ax.legend(handles=handles, loc="upper left", bbox_to_anchor=(1.005, 1.0),
              ncol=1, fontsize=8, title="Cell type", title_fontsize=9,
              frameon=True, borderaxespad=0.0)

    plt.tight_layout()
    plt.subplots_adjust(right=0.86)
    out_pdf = OUT_DIR / f"{score_key}_group_summary_labeled.pdf"
    out_png = OUT_DIR / f"{score_key}_group_summary_labeled.png"
    plt.savefig(out_pdf, bbox_inches="tight")
    plt.savefig(out_png, bbox_inches="tight", dpi=180)
    plt.close()
    stats.to_csv(OUT_DIR / f"{score_key}_group_summary_labeled.tsv", sep="\t", index=False)
    print(f"  saved {out_pdf.name}")
    return out_pdf


def main() -> None:
    cs_to_ct = build_cs_to_ct()
    print(f"hierarchy: {len(cs_to_ct)} cell_states, {len(set(cs_to_ct.values()))} cell_types")
    for efo in EFO_LABELS:
        plot_one_efo(efo, AGG, cs_to_ct)
    print("DONE")


if __name__ == "__main__":
    main()
