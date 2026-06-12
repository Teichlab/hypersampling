"""Reusable 3-ring radial figure: TF — peak — gene with pathway category encoding.

Pattern from vFB / AF sleeve supplementary figures (2026-05-22 ~ 23). Designed
to be re-applied to any cell-state / EFO / pathway-curated gene universe.

Workflow:
  1. Load gene-level GWAS_z + cell-state DE_z from snp2cell `*_gwas_scores.tsv.gz`
  2. Pick top N genes by inner_min(GWAS_z, DE_z) from a user-supplied
     pathway-labelled gene universe (`gene2category` dict)
  3. Per gene, keep top-N peaks by GWAS_z (cell-type-group eGRN edge filter)
  4. Data-driven TF selection: top N TFs by # of peaks bound in the selected
     peak set (cell-type-group edges only)
  5. Render 3 concentric rings (TF inner / peak middle / gene outer); use
     separate `pos` dicts per ring so dual-identity nodes (gene+TF) get drawn
     in both rings
  6. TF→peak edges = gray; peak→gene edges = gene's category color
  7. Outer arc band groups genes by category, with category labels

Edge filter (`edge_filter_ct`) is a broad cell-type GROUP tag found in
`G[u][v]["cell_types"]` of the heart_egrn_v1.pkl bipartite graph (e.g.
"CardiacConductionSystem", "ValveFibroblasts", "EndothelialCells").
"""
from __future__ import annotations

import gzip
import logging
import pickle
import re
from collections import Counter, defaultdict
from itertools import groupby
from pathlib import Path
from typing import Sequence

import matplotlib.pyplot as plt
import networkx as nx
import numpy as np
import pandas as pd
from matplotlib import cm
from matplotlib.colors import Normalize

log = logging.getLogger(__name__)


def _edge_in_ct(G: nx.DiGraph, u: str, v: str, ct: str) -> bool:
    if not G.has_edge(u, v):
        return False
    return ct in G[u][v].get("cell_types", frozenset())


def _peak_sort_key(p: str):
    m = re.match(r"chr([0-9XYMxym]+):(\d+)-(\d+)", p)
    if not m: return (99, 0)
    c = m.group(1).upper()
    cn = {"X": 23, "Y": 24, "M": 25}.get(c, int(c) if c.isdigit() else 99)
    return (cn, int(m.group(2)))


def plot_pathway_radial_3ring(
    *,
    # data inputs
    egrn_pkl: Path,
    gwas_tsv: Path,
    score_key: str,
    de_col: str,
    edge_filter_ct: str,
    # gene universe + categories (defines the figure pathway encoding)
    gene2category: dict[str, str],
    category_order: Sequence[str],
    category_color: dict[str, str],
    category_label: dict[str, str],
    # selection knobs
    n_top_genes: int = 20,
    n_peaks_per_gene: int = 3,
    n_top_tfs: int = 10,
    gwas_z_cap: float = 10.0,
    # output
    out_stem: Path,
    cbar_label: str | None = None,
    figsize: tuple[float, float] = (12.0, 11.0),
    # cosmetic
    r_tf: float = 1.4,
    r_peak: float = 3.0,    # pushed outward so TF labels (extending radially) don't overlap peak nodes
    r_gene: float = 4.2,
    tf_label_fontsize: float = 11,
    gene_label_fontsize: float = 13,
    snp_overlap_peaks: set[str] | None = None,
) -> dict:
    """Render TF — peak — gene 3-ring radial figure.

    Returns dict with: genes_top, top_tfs, final_peaks, tf_peak_edges,
    peak_gene_edges, fig, ax (for further customization).
    """
    # ---- load eGRN ----
    log.info("Loading eGRN ...")
    with open(egrn_pkl, "rb") as f:
        G: nx.DiGraph = pickle.load(f)
    log.info("  nodes=%d edges=%d", G.number_of_nodes(), G.number_of_edges())

    # ---- load GWAS + DE ----
    log.info("Loading GWAS+DE scores TSV (%s / %s)", score_key, de_col)
    with gzip.open(gwas_tsv, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
    keep = [0, header.index(score_key), header.index(de_col)]
    df = pd.read_csv(gwas_tsv, sep="\t", usecols=keep, compression="gzip")
    df = df.rename(columns={df.columns[0]: "node"}).set_index("node")
    gwas = df[score_key]
    de_z = df[de_col]

    # ---- pick top N_TOP_GENES from pathway universe by inner_min ----
    universe_genes = set(gene2category)
    sub = df.loc[df.index.isin(universe_genes)].copy()
    sub["inner_min"] = np.minimum(sub[score_key], sub[de_col])
    top_df = sub.sort_values("inner_min", ascending=False).head(n_top_genes)
    genes_top = list(top_df.index)
    log.info("Top %d genes by inner_min:", n_top_genes)
    for g, r in top_df.iterrows():
        log.info("  %-12s  GWAS=%9.3f  DE=%12.3f  inner=%9.3f  cat=%s",
                 g, r[score_key], r[de_col], r["inner_min"], gene2category[g])

    # ---- per-gene top peaks ----
    gene_peaks: dict[str, set[str]] = {}
    for gene in genes_top:
        cand = [(p, float(gwas.get(p, 0))) for p in G.predecessors(gene)
                if p.startswith("chr") and _edge_in_ct(G, p, gene, edge_filter_ct)]
        cand.sort(key=lambda x: x[1], reverse=True)
        gene_peaks[gene] = {p for (p, _) in cand[:n_peaks_per_gene]}
    selected_peaks = set().union(*gene_peaks.values()) if gene_peaks else set()
    log.info("union of top-%d peaks per gene: %d", n_peaks_per_gene, len(selected_peaks))

    # ---- data-driven TF selection ----
    tf_peak_count: dict[str, int] = defaultdict(int)
    tf_to_peaks: dict[str, set[str]] = defaultdict(set)
    for p in selected_peaks:
        for t in G.predecessors(p):
            if t.startswith("chr"): continue
            if t in genes_top: continue
            if not _edge_in_ct(G, t, p, edge_filter_ct): continue
            tf_to_peaks[t].add(p)
            tf_peak_count[t] += 1
    ranked = sorted(tf_peak_count.items(), key=lambda x: x[1], reverse=True)
    top_tfs = [t for t, _ in ranked[:n_top_tfs]]
    log.info("Top %d TFs by # peaks bound:", n_top_tfs)
    for t, n in ranked[:n_top_tfs]:
        log.info("  %-12s  %3d peaks", t, n)

    # ---- bridge edges ----
    tf_peak_edges, peak_gene_edges, final_peaks = [], [], set()
    for t in top_tfs:
        for gene in genes_top:
            bridge = tf_to_peaks[t] & gene_peaks[gene]
            for p in bridge:
                tf_peak_edges.append((t, p))
                peak_gene_edges.append((p, gene))
                final_peaks.add(p)
    tf_peak_edges = list(set(tf_peak_edges))
    peak_gene_edges = list(set(peak_gene_edges))
    log.info("final: %d peaks, %d TF-peak edges, %d peak-gene edges",
             len(final_peaks), len(tf_peak_edges), len(peak_gene_edges))

    # ---- layout (separate pos dicts per ring) ----
    def _gene_sort_key(g):
        cat = gene2category.get(g, "_other")
        cat_idx = category_order.index(cat) if cat in category_order else len(category_order)
        return (cat_idx, -float(top_df.loc[g, "inner_min"]))
    genes_sorted = sorted(genes_top, key=_gene_sort_key)

    pos_gene, gene_angles = {}, {}
    for i, g in enumerate(genes_sorted):
        a = np.pi / 2 - 2 * np.pi * i / max(1, len(genes_sorted))
        gene_angles[g] = a
        pos_gene[g] = (r_gene * np.cos(a), r_gene * np.sin(a))

    # Peak ordering: walk genes in `genes_sorted` (category-grouped) and emit
    # each gene's peaks contiguously. R2G is many-peak→one-gene in SCENIC+ so
    # this gives perfect category grouping on the peak ring.
    peak2genes_dict = defaultdict(set)
    gene_to_peaks: dict[str, list[str]] = defaultdict(list)
    for (p, g) in peak_gene_edges:
        peak2genes_dict[p].add(g)
        gene_to_peaks[g].append(p)
    seen_peaks: set[str] = set()
    peaks_in_order: list[str] = []
    for gene in genes_sorted:
        for p in sorted(set(gene_to_peaks.get(gene, [])), key=_peak_sort_key):
            if p in seen_peaks:
                continue
            peaks_in_order.append(p)
            seen_peaks.add(p)
    # Append any peaks not covered above (defensive — shouldn't happen for 1:1)
    for p in sorted(final_peaks, key=_peak_sort_key):
        if p not in seen_peaks:
            peaks_in_order.append(p); seen_peaks.add(p)
    pos_peak = {}
    for i, p in enumerate(peaks_in_order):
        a = np.pi / 2 - 2 * np.pi * i / max(1, len(peaks_in_order))
        pos_peak[p] = (r_peak * np.cos(a), r_peak * np.sin(a))

    tf2genes = defaultdict(set)
    for (t, p) in tf_peak_edges:
        for g in peak2genes_dict.get(p, []):
            tf2genes[t].add(g)
    tf_baryangle = {}
    for t in top_tfs:
        gs = list(tf2genes.get(t, []))
        if gs:
            vec = sum(np.exp(1j * gene_angles[g]) for g in gs) / len(gs)
            tf_baryangle[t] = np.angle(vec)
        else:
            tf_baryangle[t] = 0
    tfs_in_order = sorted(top_tfs, key=lambda t: -tf_baryangle[t])
    pos_tf, tf_angles = {}, {}
    for i, t in enumerate(tfs_in_order):
        a = np.pi / 2 - 2 * np.pi * i / max(1, len(tfs_in_order))
        tf_angles[t] = a
        pos_tf[t] = (r_tf * np.cos(a), r_tf * np.sin(a))

    # ---- colors ----
    def gwas_color(v):
        v = max(0.0, min(gwas_z_cap, v))
        return plt.get_cmap("YlOrRd")(Normalize(vmin=0, vmax=gwas_z_cap)(v))

    # ---- draw ----
    fig, ax = plt.subplots(figsize=figsize)

    # Map each peak → downstream gene's category (R2G is many-peak-to-one-gene
    # in SCENIC+ eGRN, so a peak unambiguously inherits a single category).
    peak2gene_lookup: dict[str, str] = {}
    for (p, g) in peak_gene_edges:
        peak2gene_lookup.setdefault(p, g)  # first gene wins if (unusually) >1
    def _peak_color(p: str) -> str:
        g = peak2gene_lookup.get(p)
        cat = gene2category.get(g, "_other") if g else "_other"
        return category_color.get(cat, "#7f7f7f")

    # TF→peak edges (colored by downstream gene's category)
    for (t, p) in tf_peak_edges:
        x1, y1 = pos_tf[t]; x2, y2 = pos_peak[p]
        ax.plot([x1, x2], [y1, y2], color=_peak_color(p), lw=0.7, alpha=0.55, zorder=1)

    # peak→gene edges (gene category color)
    for (p, g) in peak_gene_edges:
        x1, y1 = pos_peak[p]; x2, y2 = pos_gene[g]
        cat = gene2category.get(g, "_other")
        color = category_color.get(cat, "#7f7f7f")
        ax.plot([x1, x2], [y1, y2], color=color, lw=1.2, alpha=0.75, zorder=1)

    # TF nodes
    for t in tfs_in_order:
        x, y = pos_tf[t]
        a = tf_angles[t]
        c = gwas_color(float(gwas.get(t, 0)))
        ax.scatter(x, y, s=380, c=[c], edgecolors="black", linewidths=0.8, alpha=0.95, zorder=3)
        lx = (r_tf + 0.40) * np.cos(a); ly = (r_tf + 0.40) * np.sin(a)
        rot_deg = np.degrees(a); ha = "left"
        if np.cos(a) < 0: rot_deg += 180; ha = "right"
        ax.text(lx, ly, t, ha=ha, va="center", fontsize=tf_label_fontsize, fontweight="bold",
                rotation=rot_deg, rotation_mode="anchor", zorder=4)

    # Peak nodes (with optional SNP overlap red border)
    snp_overlap_peaks = snp_overlap_peaks or set()
    for p in final_peaks:
        x, y = pos_peak[p]
        c = gwas_color(float(gwas.get(p, 0)))
        is_snp = p in snp_overlap_peaks
        ax.scatter(x, y, s=70, c=[c],
                   edgecolors=("#d62728" if is_snp else "black"),
                   linewidths=(1.4 if is_snp else 0.35),
                   alpha=0.95, zorder=3)

    # Pathway arc + labels
    r_arc_in, r_arc_out = r_gene - 0.25, r_gene + 0.25
    arc_spans = []
    for cat, members_iter in groupby(genes_sorted, key=lambda gg: gene2category.get(gg, "_other")):
        members = list(members_iter)
        if cat not in category_order: continue
        angs = [gene_angles[g] for g in members]
        step = 2 * np.pi / max(1, len(genes_sorted))
        arc_spans.append((cat, min(angs) - step/2, max(angs) + step/2))
    for cat, a_lo, a_hi in arc_spans:
        color = category_color[cat]
        theta = np.linspace(a_lo, a_hi, 80)
        x_in  = r_arc_in  * np.cos(theta); y_in  = r_arc_in  * np.sin(theta)
        x_out = r_arc_out * np.cos(theta); y_out = r_arc_out * np.sin(theta)
        ax.fill(np.concatenate([x_in, x_out[::-1]]),
                np.concatenate([y_in, y_out[::-1]]),
                color=color, alpha=0.30, zorder=1.5, edgecolor=color, linewidth=0.6)
        a_mid = (a_lo + a_hi) / 2
        # Push pathway label well outside the radial gene-label reach so it
        # never collides with gene names (gene labels extend outward radially).
        r_cat_label = r_gene + 2.5
        lx = r_cat_label * np.cos(a_mid); ly = r_cat_label * np.sin(a_mid)
        ax.text(lx, ly, category_label.get(cat, cat),
                ha="center", va="center", fontsize=10.5, fontweight="bold",
                color=color, rotation=0, zorder=5)

    # Gene nodes
    for g in genes_sorted:
        x, y = pos_gene[g]
        c = gwas_color(float(gwas.get(g, 0)))
        cat = gene2category.get(g, "_other")
        label_color = category_color.get(cat, "black")
        ax.scatter(x, y, s=420, c=[c], edgecolors=label_color, linewidths=1.6, alpha=0.95, zorder=3)
        a = gene_angles[g]
        lx = (r_gene + 0.40) * np.cos(a); ly = (r_gene + 0.40) * np.sin(a)
        rot_deg = np.degrees(a); ha = "left"
        if np.cos(a) < 0: rot_deg += 180; ha = "right"
        ax.text(lx, ly, g, ha=ha, va="center", fontsize=gene_label_fontsize, fontweight="bold",
                color="black", rotation=rot_deg, rotation_mode="anchor", zorder=4)

    ax.set_aspect("equal")
    ax.set_xlim(-r_gene - 3.2, r_gene + 3.2)
    ax.set_ylim(-r_gene - 3.2, r_gene + 3.2)
    ax.axis("off")

    # Colorbar — linear 0..gwas_z_cap with 6 evenly-spaced ticks (auto-scaled to cap)
    sm = cm.ScalarMappable(norm=Normalize(vmin=0, vmax=gwas_z_cap), cmap="YlOrRd"); sm.set_array([])
    cbar = fig.colorbar(sm, ax=ax, shrink=0.55, pad=0.04)
    cbar.set_label(cbar_label or f"GWAS_z (capped at {gwas_z_cap:g})", fontsize=10)
    ticks = np.linspace(0, gwas_z_cap, 6)
    cbar.set_ticks(ticks)
    cbar.set_ticklabels([f"{t:g}" if abs(t - round(t)) > 1e-9 else f"{int(round(t))}"
                         for t in ticks])

    plt.tight_layout()
    out_stem = Path(out_stem)
    out_stem.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(f"{out_stem}.pdf", bbox_inches="tight")
    fig.savefig(f"{out_stem}.png", bbox_inches="tight", dpi=180)
    log.info("Wrote: %s.pdf / .png", out_stem)

    # Edge TSVs
    pd.DataFrame(tf_peak_edges, columns=["TF", "peak"]).to_csv(
        f"{out_stem}_tf_peak_edges.tsv", sep="\t", index=False)
    pd.DataFrame(peak_gene_edges, columns=["peak", "gene"]).assign(
        category=lambda d: d["gene"].map(gene2category)
    ).to_csv(f"{out_stem}_peak_gene_edges.tsv", sep="\t", index=False)

    return {
        "genes_top": genes_top,
        "top_tfs": top_tfs,
        "final_peaks": final_peaks,
        "tf_peak_edges": tf_peak_edges,
        "peak_gene_edges": peak_gene_edges,
        "fig": fig,
        "ax": ax,
    }
