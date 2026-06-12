#!/usr/bin/env python3
"""
050_locus_plots.py — Three-level SNP-centred locus visualisation
=================================================================

For each variant × cell type, produces three figures:

Level 1 (default 50 kb):
    Track 1: ATAC BigWig for all groups (focal cell type at bottom, bold)
    Track 2: Common-variant scatter (y = predicted log2FC, colour = LD r²)
    Track 3: Gene annotations
    Pale blue zone marks level-2 window.

Level 2 (default 1 kb):
    Track 1: Allelic ATAC pileup (REF/ALT from het donors)
    Track 2: Allelic ATAC delta (ALT−REF)
    Track 3: Predicted REF/ALT profiles (overlay)
    Track 4: Predicted ALT−REF delta
    Track 5: P2G links
    Pale blue zone marks level-3 window.

Level 3 (default 100 bp):
    Track 1: REF nucleotide attribution
    Track 2: Δ attribution (ALT − REF)

Depends on 010, 015 (for level 1), and 020 (for level 3).

Usage:
    source config.sh
    python 050_locus_plots.py
    python 050_locus_plots.py --workers 12
"""

import argparse
import csv
import json
import os
import sys
import time
from datetime import datetime
from multiprocessing import Pool

import numpy as np

import pipeline_config as cfg

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.path import Path as MplPath
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D
from matplotlib.font_manager import FontProperties
from matplotlib.ticker import FuncFormatter
import matplotlib.patheffects as pe

BASES = ["A", "C", "G", "T"]
BASE_COLOURS = {"A": "#109648", "C": "#255C99", "G": "#F7B32B", "T": "#D62839"}
REF_COLOUR = "#555555"
ALT_COLOUR = "#D62839"
NEG_COLOUR = "#4A90D9"
HIGHLIGHT_COLOUR = "#A8D8EA"
PROFILE_LEN = 1000
SEQ_LEN = cfg.INPUT_LEN

# LocusZoom-style LD colour palette
LD_COLOURS = [
    (0.8, 1.0, "#D62839"),   # high LD — red
    (0.6, 0.8, "#FF8C00"),   # moderate-high — orange
    (0.4, 0.6, "#4CAF50"),   # moderate — green
    (0.2, 0.4, "#5BC0EB"),   # low — light blue / cyan
    (0.0, 0.2, "#1B3A5C"),   # very low — dark navy
]
LD_COLOUR_NA = "#AAAAAA"           # LD unavailable — grey
LD_COLOUR_INDEX = "#7B2D8E"        # lead / index SNP — purple


# ---------------------------------------------------------------------------
# Styling helpers
# ---------------------------------------------------------------------------

def _ld_colour(r2):
    """Map an r² value to a LocusZoom-style colour."""
    if r2 is None or (isinstance(r2, float) and np.isnan(r2)):
        return LD_COLOUR_NA
    for r2_min, r2_max, colour in LD_COLOURS:
        if r2_min <= r2 <= r2_max:
            return colour
    return LD_COLOUR_NA


def _style_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(axis="y", labelsize=7)


def _variant_line(ax, pos):
    ax.axvline(pos, color=ALT_COLOUR, lw=1, ls="--", alpha=0.7, zorder=100)


def _highlight_zone(ax, center, half_width):
    """Pale blue zone for child-level window."""
    ax.axvspan(center - half_width, center + half_width,
               color=HIGHLIGHT_COLOUR, alpha=0.2, zorder=0)


def _format_axis(ax, chrom):
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(v):,}"))
    ax.set_xlabel(f"{chrom} position (bp)", fontsize=8)


# ---------------------------------------------------------------------------
# Sequence logo
# ---------------------------------------------------------------------------

def _letter_path(letter, x, y, height, width=1.0):
    fp = FontProperties(family="DejaVu Sans", weight="bold")
    tp = TextPath((0, 0), letter, size=1, prop=fp)
    bbox = tp.get_extents()
    sx = width / max(bbox.width, 1e-6)
    sy = abs(height) / max(bbox.height, 1e-6)
    transform = Affine2D().scale(sx, sy).translate(x, y if height > 0 else y + height)
    return mpatches.PathPatch(tp.transformed(transform),
                               facecolor=BASE_COLOURS[letter], edgecolor="none", lw=0)


def plot_logo(ax, scores, positions=None):
    """Positive/negative attribution logo."""
    if scores is None or len(scores) == 0:
        ax.text(0.5, 0.5, "No attribution", transform=ax.transAxes,
                ha="center", va="center", fontsize=8, color="0.5")
        return
    L = scores.shape[0]
    if positions is None:
        positions = np.arange(L)
    for i in range(L):
        pos_vals = [(float(scores[i, j]), b) for j, b in enumerate(BASES) if scores[i, j] >= 0]
        neg_vals = [(float(scores[i, j]), b) for j, b in enumerate(BASES) if scores[i, j] < 0]
        pos_vals.sort(key=lambda x: x[0])
        neg_vals.sort(key=lambda x: abs(x[0]))
        y_off = 0.0
        for val, base in pos_vals:
            if abs(val) < 1e-6:
                continue
            ax.add_patch(_letter_path(base, positions[i] - 0.5, y_off, val))
            y_off += val
        y_off = 0.0
        for val, base in neg_vals:
            if abs(val) < 1e-6:
                continue
            ax.add_patch(_letter_path(base, positions[i] - 0.5, y_off + val, -val))
            y_off += val
    ax.set_xlim(positions[0] - 1, positions[-1] + 1)
    ymax = np.max(np.sum(np.clip(scores, 0, None), axis=1)) * 1.1
    ymin = np.min(np.sum(np.clip(scores, None, 0), axis=1)) * 1.1
    ax.set_ylim(min(ymin, -0.01), max(ymax, 0.01))
    ax.axhline(0, color="grey", lw=0.5, zorder=0)


# ---------------------------------------------------------------------------
# Coverage helpers
# ---------------------------------------------------------------------------

def _bw_coverage(bw_path, chrom, start, end):
    import pyBigWig
    bw = pyBigWig.open(bw_path)
    try:
        vals = bw.values(chrom, start, end)
    finally:
        bw.close()
    return np.nan_to_num(np.array(vals, dtype=np.float64), nan=0.0)


def _discover_bigwigs(ct_cfg):
    items = ct_cfg.sibling_bigwigs() if hasattr(ct_cfg, "sibling_bigwigs") else []
    if not items and os.path.exists(ct_cfg.bigwig_path):
        items = [(ct_cfg.cell_type, ct_cfg.bigwig_path)]
    return [(ct, p) for ct, p in items if os.path.exists(p)]


# ---------------------------------------------------------------------------
# Allele-specific coverage
# ---------------------------------------------------------------------------

_cells_cache = None

def _load_cells():
    global _cells_cache
    if _cells_cache is not None:
        return _cells_cache
    import pandas as pd
    if not os.path.exists(cfg.SCGENETICS_CELLS_CSV):
        _cells_cache = pd.DataFrame()
        return _cells_cache
    _cells_cache = pd.read_csv(cfg.SCGENETICS_CELLS_CSV, index_col="barcode")
    return _cells_cache


def compute_allelic_coverage(chrom, pos_0, ref, alt, cell_type, cell_type_key, start, end):
    """REF/ALT coverage from het-donor BAMs. Returns (ref_cov, alt_cov, n_donors)."""
    import pysam
    het_donors = cfg.get_het_donors(chrom, pos_0 + 1, ref, alt)
    if not het_donors:
        return None, None, 0

    cells = _load_cells()
    if cells.empty or cell_type_key not in cells.columns:
        return None, None, 0
    ct_barcodes = set(cells.index[cells[cell_type_key] == cell_type])

    ref_cov = np.zeros(end - start, dtype=np.float64)
    alt_cov = np.zeros(end - start, dtype=np.float64)
    n_used = 0

    for donor in het_donors:
        bam_path = os.path.join(cfg.SCGENETICS_BAM_DIR, f"{donor}_atac.bam")
        if not os.path.exists(bam_path):
            continue
        try:
            bam = pysam.AlignmentFile(bam_path, "rb")
        except Exception:
            continue
        donor_had = False
        for read in bam.fetch(chrom, start, end):
            try:
                cb = read.get_tag("CB")
            except KeyError:
                continue
            if cb not in ct_barcodes:
                continue
            if read.reference_start > pos_0 or read.reference_end <= pos_0:
                continue
            read_pos = None
            for q, r in read.get_aligned_pairs(matches_only=True):
                if r == pos_0:
                    read_pos = q
                    break
            if read_pos is None or read.query_sequence is None:
                continue
            base = read.query_sequence[read_pos].upper()
            if base == ref:
                bucket = ref_cov
            elif base == alt:
                bucket = alt_cov
            else:
                continue
            donor_had = True
            fs = max(read.reference_start, start) - start
            fe = min(read.reference_end, end) - start
            if fs < fe:
                bucket[fs:fe] += 1
        bam.close()
        if donor_had:
            n_used += 1

    if ref_cov.sum() + alt_cov.sum() == 0:
        return None, None, 0
    return ref_cov, alt_cov, len(het_donors)


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------

def load_variant_data(ct_cfg, chrom, pos, ref, alt):
    """Load all precomputed data for a variant."""
    v = cfg.Variant(chrom, pos, ref, alt)
    vdir = ct_cfg.variant_dir(v)
    data = {"chrom": chrom, "pos": pos, "ref": ref, "alt": alt, "label": v.label}

    # 010 outputs
    for key, fname in [("ref_profile", "ref_profile.npy"),
                       ("alt_profile", "alt_profile.npy")]:
        path = os.path.join(vdir, fname)
        data[key] = np.load(path) if os.path.exists(path) else None

    meta_path = os.path.join(vdir, "metadata.json")
    data["metadata"] = {}
    if os.path.exists(meta_path):
        with open(meta_path) as f:
            data["metadata"] = json.load(f)

    if data["ref_profile"] is None:
        return None

    # 015 region variants
    rv_path = os.path.join(vdir, "region_variants.tsv")
    data["region_variants"] = None
    if os.path.exists(rv_path):
        import pandas as pd
        data["region_variants"] = pd.read_csv(rv_path, sep="\t")

    # 020 attribution
    for key, fname in [("shap_ref", "shap_ref_projected.npy"),
                       ("shap_alt", "shap_alt_projected.npy")]:
        path = os.path.join(vdir, fname)
        data[key] = np.load(path) if os.path.exists(path) else None

    return data


def get_seq_start(data):
    return int(data.get("metadata", {}).get("seq_start", data["pos"] - SEQ_LEN // 2))


def get_profile_tracks(data):
    seq_start = get_seq_start(data)
    ref_prof = data["ref_profile"].copy()
    alt_prof = data["alt_profile"].copy()
    if ref_prof.ndim > 1:
        ref_prof = ref_prof.mean(axis=0)
        alt_prof = alt_prof.mean(axis=0)
    if len(ref_prof) > PROFILE_LEN:
        trim = (len(ref_prof) - PROFILE_LEN) // 2
        ref_prof = ref_prof[trim:trim + PROFILE_LEN]
        alt_prof = alt_prof[trim:trim + PROFILE_LEN]
    offset = (SEQ_LEN - PROFILE_LEN) // 2
    pstart = seq_start + offset
    px = np.arange(pstart, pstart + len(ref_prof))
    return px, ref_prof, alt_prof


# ---------------------------------------------------------------------------
# Gene track (shared across levels)
# ---------------------------------------------------------------------------

def plot_gene_track(ax, chrom, start, end):
    genes, exons = cfg.load_genes(chrom, start, end)
    ax.set_xlim(start, end)
    ax.set_ylim(-0.1, 1.05)
    ax.set_ylabel("Genes", fontsize=8, rotation=0, ha="right", va="center")
    ax.set_yticks([])
    for sp in ["top", "right", "left"]:
        ax.spines[sp].set_visible(False)
    if not genes:
        return

    sorted_g = sorted(genes.items(), key=lambda x: x[1]["start"])
    row_end = []
    row_assign = {}
    pad = (end - start) * 0.02
    for name, info in sorted_g:
        placed = False
        for i, re in enumerate(row_end):
            if info["start"] > re + pad:
                row_assign[name] = i
                row_end[i] = info["end"]
                placed = True
                break
        if not placed:
            row_assign[name] = len(row_end)
            row_end.append(info["end"])

    n_rows = max(row_assign.values()) + 1 if row_assign else 1
    rh = 1.0 / (n_rows + 0.5)
    gc = "#2D3142"
    for gn, info in genes.items():
        row = row_assign.get(gn, 0)
        yc = 1.0 - (row + 0.5) * rh
        gs = max(info["start"], start)
        ge = min(info["end"], end)
        ax.plot([gs, ge], [yc, yc], color=gc, lw=0.8, zorder=1)
        arrow = ">" if info["strand"] == "+" else "<"
        span = ge - gs
        n_arr = max(1, int(span / ((end - start) * 0.03)))
        for ap in np.linspace(gs, ge, n_arr + 2)[1:-1]:
            ax.text(ap, yc, arrow, fontsize=9, ha="center", va="center",
                    color=gc, alpha=0.4, zorder=1)
        eh = rh * 0.55
        for es, ee in exons.get(gn, []):
            if ee < start or es > end:
                continue
            ax.add_patch(mpatches.Rectangle(
                (max(es, start), yc - eh/2), min(ee, end) - max(es, start), eh,
                facecolor=gc, edgecolor="none", zorder=2))
        ax.text((gs + ge) / 2, yc + eh/2 + 0.02, gn,
                fontsize=5.5, ha="center", va="bottom", fontstyle="italic", color=gc)


# ---------------------------------------------------------------------------
# TSS lookup from GTF
# ---------------------------------------------------------------------------

def _lookup_tss(chrom, gene_names):
    """Look up TSS positions for specific genes from the GTF.

    Scans the GTF for gene-level entries matching the requested names
    on the given chromosome. Returns {gene_name: tss_position}.
    """
    if not gene_names or not os.path.exists(cfg.GTF_FILE):
        return {}
    import gzip
    remaining = set(gene_names)
    result = {}
    opener = gzip.open if cfg.GTF_FILE.endswith(".gz") else open
    with opener(cfg.GTF_FILE, "rt") as f:
        for line in f:
            if not remaining:
                break
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[0] != chrom or fields[2] != "gene":
                continue
            gene_name = ""
            for attr in fields[8].split(";"):
                attr = attr.strip()
                if attr.startswith("gene_name") and '"' in attr:
                    gene_name = attr.split('"')[1]
                    break
            if gene_name in remaining:
                tss = int(fields[3]) if fields[6] == "+" else int(fields[4])
                result[gene_name] = tss
                remaining.discard(gene_name)
    return result


# ---------------------------------------------------------------------------
# P2G track (level 2)
# ---------------------------------------------------------------------------

def plot_p2g_track(ax, chrom, start, end, cell_type, cell_type_key, fdr_thresh,
                   min_corr=0.0, ct_cfg=None):
    links = cfg.load_p2g_links(chrom, start, end, cell_type, cell_type_key)
    ax.set_xlim(start, end)
    ax.set_ylim(0, 1)
    ax.set_ylabel("P2G\nlinks", fontsize=8, rotation=0, ha="right", va="center")
    ax.set_yticks([])
    for sp in ["top", "right", "left"]:
        ax.spines[sp].set_visible(False)

    # Filter by FDR and minimum absolute correlation
    links = [l for l in links if l["fdr"] < fdr_thresh
             and abs(l["correlation"]) >= min_corr]
    if not links:
        return

    # Background: focal cell type ATAC BigWig (pale yellow, low alpha)
    show_atac_bg = os.environ.get("SHOW_ATAC_IN_P2G", "1") not in ("0", "false", "False", "no")
    if show_atac_bg and ct_cfg is not None:
        bw_path = ct_cfg.bigwig_path if hasattr(ct_cfg, "bigwig_path") else None
        if bw_path and os.path.exists(bw_path):
            try:
                cov = _bw_coverage(bw_path, chrom, start, end)
                cov_max = np.max(cov)
                if cov_max > 0:
                    cov_norm = cov / cov_max * 0.9
                    x = np.arange(start, end)
                    ax.fill_between(x, cov_norm, color="#F5D76E", alpha=0.2,
                                    lw=0, zorder=0)
            except Exception:
                pass

    # Draw all peak bars as grey boxes
    drawn = set()
    for link in links:
        pk = (link["peak_start"], link["peak_end"])
        if pk not in drawn:
            drawn.add(pk)
            ax.axvspan(link["peak_start"], link["peak_end"],
                       ymin=0, ymax=0.1, color="#CCCCCC", alpha=0.5, zorder=1)

    # Find the peak that intersects the SNP at the centre of the window
    snp_pos = (start + end) / 2
    focal_links = [l for l in links
                   if l["peak_start"] <= snp_pos <= l["peak_end"]]
    if not focal_links:
        return

    # Deduplicate by gene (keep strongest correlation per gene)
    best = {}
    for link in focal_links:
        gn = link["gene_name"]
        if gn not in best or abs(link["correlation"]) > abs(best[gn]["correlation"]):
            best[gn] = link
    unique_links = list(best.values())

    # Look up TSS for linked genes from GTF
    gene_names_needed = set(l["gene_name"] for l in unique_links)
    gene_tss = _lookup_tss(chrom, gene_names_needed)

    # Annotate each link with TSS position and distance
    for link in unique_links:
        gn = link["gene_name"]
        if gn in gene_tss:
            link["_tss"] = gene_tss[gn]
            link["_dist_to_tss"] = gene_tss[gn] - int(snp_pos)
        else:
            link["_tss"] = None
            link["_dist_to_tss"] = None

    # Split: genes with TSS left of SNP → left antenna, right → right antenna
    left = []
    right = []
    for l in unique_links:
        if l["_tss"] is not None:
            if l["_tss"] < snp_pos:
                left.append(l)
            else:
                right.append(l)
        else:
            right.append(l)  # default to right if TSS unknown
    left.sort(key=lambda x: abs(x["correlation"]))
    right.sort(key=lambda x: abs(x["correlation"]))

    # Focal peak center (all focal links share same peak)
    pc = focal_links[0]["peak_center"]

    # Estimate text width in data coordinates for arc endpoint placement.
    # Uses approximate character metrics for italic bold DejaVu Sans at 7.8pt.
    ax_bbox = ax.get_position()
    fig_width_pts = ax.figure.get_figwidth() * 72
    ax_width_pts = ax_bbox.width * fig_width_pts
    data_range = end - start
    pts_to_data = data_range / ax_width_pts
    char_width_pts = 4.3  # approximate for italic bold 7.8pt DejaVu Sans

    def _estimate_text_width(label):
        return len(label) * char_width_pts * pts_to_data

    def _draw(link, arm_y, edge_x, ha):
        corr = link["correlation"]
        arm_colour = ALT_COLOUR if corr > 0 else NEG_COLOUR
        lw = 1.5
        alpha = 0.8

        # Label: gene name (r=±0.XX, XX.Xkb)
        dist_str = ""
        if link["_dist_to_tss"] is not None:
            d = abs(link["_dist_to_tss"])
            if d >= 1000:
                dist_str = f", {d/1000:.1f}kb"
            else:
                dist_str = f", {d}bp"
        label = f"{link['gene_name']} (r={corr:+.2f}{dist_str})"

        # Text offset from plot edge (same as original)
        offset = -(end - start) * 0.008 if edge_x == end else (end - start) * 0.008
        text_x = edge_x + offset

        # Draw the text label
        ax.text(text_x, arm_y, label, fontsize=7.8, color=arm_colour,
                ha=ha, va="center", fontstyle="italic", fontweight="bold",
                path_effects=[pe.withStroke(linewidth=2.5, foreground="white")],
                zorder=5)

        # Compute arc endpoint at the inner edge of the text label
        text_w = _estimate_text_width(label)
        gap = data_range * 0.004

        if ha == "right":
            # Text right-aligned: right edge at text_x, extends left.
            # Inner edge (closest to peak) is the left edge.
            arc_end_x = text_x - text_w - gap
        else:
            # Text left-aligned: left edge at text_x, extends right.
            # Inner edge (closest to peak) is the right edge.
            arc_end_x = text_x + text_w + gap

        # Clamp so the arc endpoint stays between the peak centre and label
        if ha == "right":
            arc_end_x = max(arc_end_x, pc + gap)
        else:
            arc_end_x = min(arc_end_x, pc - gap)

        # Quadratic Bézier arc: peak centre (bottom) → label edge (arm height)
        # Control point at horizontal midpoint, bowing above the arm height.
        arc_start = (pc, 0.1)
        arc_end = (arc_end_x, arm_y)
        mid_x = (pc + arc_end_x) / 2
        control_y = min(arm_y + 0.12, 1.05)

        verts = [arc_start, (mid_x, control_y), arc_end]
        codes = [MplPath.MOVETO, MplPath.CURVE3, MplPath.CURVE3]
        path = MplPath(verts, codes)
        patch = mpatches.PathPatch(path, facecolor="none", edgecolor=arm_colour,
                                    lw=lw, alpha=alpha, capstyle="round", zorder=3)
        ax.add_patch(patch)

    # Grey dot at peak center
    ax.scatter(pc, 0.1, s=14, color="#999999", zorder=4,
               edgecolors="white", linewidths=0.3)

    for group, ex, ha in [(left, start, "left"), (right, end, "right")]:
        if group:
            for link, y in zip(group, np.linspace(0.15, 0.95, len(group))):
                _draw(link, y, ex, ha)


# ---------------------------------------------------------------------------
# Level 1 plot
# ---------------------------------------------------------------------------

def plot_level1(data, ct_cfg, dpi=200, fmt="pdf"):
    """50 kb window: ATAC BigWigs + variant scatter + genes."""
    pos = data["pos"]
    chrom = data["chrom"]
    half = cfg.LEVEL1_WINDOW // 2
    view_start = pos - half
    view_end = pos + half

    # BigWigs
    bigwigs = _discover_bigwigs(ct_cfg)
    focal = ct_cfg.cell_type
    bw_covs = {}
    focal_cov = None
    for ct_name, bw_path in bigwigs:
        try:
            cov = _bw_coverage(bw_path, chrom, view_start, view_end)
        except Exception:
            cov = np.zeros(view_end - view_start)
        bw_covs[ct_name] = cov
        if ct_name == focal:
            focal_cov = cov

    if focal_cov is None and bw_covs:
        focal = list(bw_covs.keys())[0]
        focal_cov = bw_covs[focal]

    # Sort by similarity to focal (most similar last = bottom)
    def _corr(a, b):
        if np.std(a) == 0 or np.std(b) == 0:
            return -2.0
        return float(np.corrcoef(a, b)[0, 1])

    others = [ct for ct in bw_covs if ct != focal]
    others.sort(key=lambda ct: _corr(bw_covs[ct], focal_cov))
    ordered = others + ([focal] if focal in bw_covs else [])
    bw_ymax = max((np.max(c) for c in bw_covs.values() if c.size), default=1.0)
    if bw_ymax <= 0:
        bw_ymax = 1.0

    panels = []
    for i, ct_name in enumerate(ordered):
        panels.append((f"atac_{i}", 0.4))
    panels.append(("variant_scatter", 1.5))
    panels.append(("genes", 1.0))

    fig, axes = plt.subplots(len(panels), 1,
                              figsize=(12, max(5, sum(h for _, h in panels) * 0.85)),
                              height_ratios=[h for _, h in panels],
                              sharex=True, constrained_layout=True)
    if len(panels) == 1:
        axes = [axes]
    panel = {n: axes[i] for i, (n, _) in enumerate(panels)}

    # Level-2 highlight
    l2_half = cfg.LEVEL2_WINDOW // 2
    for ax in axes:
        _highlight_zone(ax, pos, l2_half)

    # ATAC BigWig tracks
    x = np.arange(view_start, view_end)
    bw_col = "#444444"
    for i, ct_name in enumerate(ordered):
        ax = panel[f"atac_{i}"]
        cov = bw_covs[ct_name]
        ax.fill_between(x, cov, color=bw_col, alpha=0.55, lw=0)
        ax.plot(x, cov, color=bw_col, lw=0.5, alpha=0.8)
        ax.set_ylabel(ct_name[:28], fontsize=6.5, rotation=0, ha="right", va="center",
                       fontweight="bold" if ct_name == focal else "normal")
        ax.set_ylim(0, bw_ymax * 1.05)
        _variant_line(ax, pos)
        _style_ax(ax)

    # Variant scatter track
    ax = panel["variant_scatter"]
    rv = data.get("region_variants")
    if rv is not None and len(rv) > 0:
        rv_in = rv[(rv["pos_0based"] >= view_start) & (rv["pos_0based"] < view_end)]
        positions = rv_in["pos_0based"].values
        log2fcs = rv_in["pred_log2fc"].values
        r2_vals = rv_in["r2_with_index"].values.copy()
        is_index = rv_in["is_index"].values

        # Tighten xlim to actual data extent (with 2% margin)
        if len(positions) > 0:
            data_min = positions.min()
            data_max = positions.max()
            margin = max((data_max - data_min) * 0.02, 500)
            view_start = min(view_start, data_min - margin)
            view_end = max(view_end, data_max + margin)
            view_start = max(view_start, data_min - margin)
            view_end = min(view_end, data_max + margin)

        # LD-coloured background variants (non-index)
        for i in range(len(positions)):
            if is_index[i]:
                continue
            r2 = r2_vals[i]
            colour = _ld_colour(r2)
            ax.scatter(positions[i], log2fcs[i], c=colour,
                       s=18, edgecolors="white", linewidths=0.3,
                       alpha=0.85, zorder=5)

        # Index SNP on top
        for i in range(len(positions)):
            if is_index[i]:
                ax.scatter(positions[i], log2fcs[i], c=LD_COLOUR_INDEX,
                           s=90, zorder=10, edgecolors="black",
                           linewidths=1.0, marker="D")

        ax.axhline(0, color="grey", lw=0.5, alpha=0.5)
        ax.set_ylabel("Predicted\nlog2FC", fontsize=8, rotation=0, ha="right", va="center")

        # LocusZoom-style LD legend
        legend_handles = [
            mpatches.Patch(color=LD_COLOUR_INDEX, label="Index SNP"),
            mpatches.Patch(color=LD_COLOURS[0][2], label="r² ≥ 0.8"),
            mpatches.Patch(color=LD_COLOURS[1][2], label="0.6 ≤ r² < 0.8"),
            mpatches.Patch(color=LD_COLOURS[2][2], label="0.4 ≤ r² < 0.6"),
            mpatches.Patch(color=LD_COLOURS[3][2], label="0.2 ≤ r² < 0.4"),
            mpatches.Patch(color=LD_COLOURS[4][2], label="r² < 0.2"),
            mpatches.Patch(color=LD_COLOUR_NA, label="LD N/A"),
        ]
        ax.legend(handles=legend_handles, fontsize=5.5, loc="upper right",
                  frameon=True, framealpha=0.85, edgecolor="0.8", ncol=2)
    else:
        ax.text(0.5, 0.5, "No region variant data (run 015 first)",
                transform=ax.transAxes, ha="center", va="center",
                fontsize=9, color="0.5")

    _variant_line(ax, pos)
    _style_ax(ax)

    # Gene track
    plot_gene_track(panel["genes"], chrom, view_start, view_end)
    _variant_line(panel["genes"], pos)
    _format_axis(axes[-1], chrom)
    axes[-1].set_xlim(view_start, view_end)

    meta = data.get("metadata", {})
    log2fc = meta.get("log2fc_mean")
    title = (f"{chrom}:{pos:,} {data['ref']}>{data['alt']}  "
             f"({ct_cfg.cell_type})")
    if log2fc is not None:
        title += f"  pred log2FC={float(log2fc):.3f}"
    fig.suptitle(title + "  [Level 1]", fontsize=10, fontweight="bold")

    vdir = ct_cfg.variant_dir(cfg.Variant(chrom, pos, data["ref"], data["alt"]))
    out = os.path.join(vdir, "locus_plots", f"level1.{fmt}")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    fig.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


# ---------------------------------------------------------------------------
# Level 2 plot
# ---------------------------------------------------------------------------

def plot_level2(data, ct_cfg, dpi=200, fmt="pdf"):
    """1 kb window: allelic ATAC, predictions, P2G links."""
    pos = data["pos"]
    chrom = data["chrom"]
    half = cfg.LEVEL2_WINDOW // 2
    view_start = pos - half
    view_end = pos + half

    # Allelic coverage
    ref_cov, alt_cov, n_het = compute_allelic_coverage(
        chrom, pos, data["ref"], data["alt"],
        ct_cfg.cell_type, ct_cfg.cell_type_key, view_start, view_end)
    has_allelic = ref_cov is not None

    _p2g_raw = cfg.load_p2g_links(chrom, view_start, view_end,
                                    ct_cfg.cell_type, ct_cfg.cell_type_key)
    has_p2g = any(l["fdr"] < cfg.P2G_PLOT_FDR
                  and abs(l["correlation"]) >= cfg.P2G_MIN_CORR
                  and l["peak_start"] <= pos <= l["peak_end"]
                  for l in _p2g_raw)

    panels = []
    if has_allelic:
        panels.extend([("allelic_atac", 0.8), ("delta_atac", 0.8)])
    panels.append(("pred_profile", 1.0))
    panels.append(("delta_profile", 0.8))
    if has_p2g:
        panels.append(("p2g", 2.4))

    fig, axes = plt.subplots(len(panels), 1,
                              figsize=(11, max(4, sum(h for _, h in panels) * 0.95)),
                              height_ratios=[h for _, h in panels],
                              sharex=True, constrained_layout=True)
    if len(panels) == 1:
        axes = [axes]
    pm = {n: axes[i] for i, (n, _) in enumerate(panels)}
    x = np.arange(view_start, view_end)

    # Level-3 highlight
    l3_half = cfg.LEVEL3_WINDOW // 2
    for ax in axes:
        _highlight_zone(ax, pos, l3_half)

    # Allelic ATAC pileup
    if has_allelic:
        ax = pm["allelic_atac"]
        ax.bar(x, ref_cov, width=1.0, color=REF_COLOUR, alpha=0.35,
               edgecolor="none", label="REF")
        ax.bar(x, alt_cov, width=1.0, color=ALT_COLOUR, alpha=0.25,
               edgecolor="none", label="ALT")
        ax.set_ylabel("Allelic\nATAC", fontsize=8, rotation=0, ha="right", va="center")
        ax.legend(fontsize=7, loc="upper right", frameon=False,
                  title=f"{n_het} het donors", title_fontsize=6)
        _variant_line(ax, pos)
        _style_ax(ax)

        # Delta allelic ATAC
        ax = pm["delta_atac"]
        da = alt_cov - ref_cov
        colours = [ALT_COLOUR if d >= 0 else NEG_COLOUR for d in da]
        ax.bar(x, da, width=1.0, color=colours, alpha=0.5, edgecolor="none")
        ax.axhline(0, color="grey", lw=0.5)
        ax.set_ylabel("Δ ATAC\nALT−REF", fontsize=8, rotation=0, ha="right", va="center")
        _variant_line(ax, pos)
        _style_ax(ax)

    # Predicted profiles (REF/ALT overlay)
    ax = pm["pred_profile"]
    px, ref_prof, alt_prof = get_profile_tracks(data)
    mask = (px >= view_start) & (px < view_end)
    ax.plot(px[mask], ref_prof[mask], color=REF_COLOUR, lw=0.9, label="REF")
    ax.plot(px[mask], alt_prof[mask], color=ALT_COLOUR, lw=0.9, label="ALT")
    ax.fill_between(px[mask], ref_prof[mask], color=REF_COLOUR, alpha=0.12, lw=0)
    ax.fill_between(px[mask], alt_prof[mask], color=ALT_COLOUR, alpha=0.10, lw=0)
    ax.set_ylabel("Predicted\nprofile", fontsize=8, rotation=0, ha="right", va="center")
    ax.legend(fontsize=7, loc="upper right", frameon=False)
    _variant_line(ax, pos)
    _style_ax(ax)

    # Delta predicted
    ax = pm["delta_profile"]
    delta = alt_prof - ref_prof
    dmask = mask
    pxm = px[dmask]
    dm = delta[dmask]
    if len(pxm):
        ax.fill_between(pxm, dm, where=dm >= 0, color=ALT_COLOUR, alpha=0.4, lw=0)
        ax.fill_between(pxm, dm, where=dm < 0, color=NEG_COLOUR, alpha=0.4, lw=0)
        ax.plot(pxm, dm, color="black", lw=0.6, alpha=0.5)
    ax.axhline(0, color="grey", lw=0.5)
    ax.set_ylabel("Δ predicted\nALT−REF", fontsize=8, rotation=0, ha="right", va="center")
    _variant_line(ax, pos)
    _style_ax(ax)

    # P2G links
    if has_p2g:
        plot_p2g_track(pm["p2g"], chrom, view_start, view_end,
                       ct_cfg.cell_type, ct_cfg.cell_type_key,
                       fdr_thresh=cfg.P2G_PLOT_FDR, min_corr=cfg.P2G_MIN_CORR,
                       ct_cfg=ct_cfg)
        _variant_line(pm["p2g"], pos)

    _format_axis(axes[-1], chrom)
    axes[-1].set_xlim(view_start, view_end)

    meta = data.get("metadata", {})
    log2fc = meta.get("log2fc_mean")
    title = (f"{chrom}:{pos:,} {data['ref']}>{data['alt']}  ({ct_cfg.cell_type})")
    if log2fc is not None:
        title += f"  pred log2FC={float(log2fc):.3f}"
    fig.suptitle(title + "  [Level 2]", fontsize=10, fontweight="bold")

    vdir = ct_cfg.variant_dir(cfg.Variant(chrom, pos, data["ref"], data["alt"]))
    out = os.path.join(vdir, "locus_plots", f"level2.{fmt}")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    fig.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


# ---------------------------------------------------------------------------
# Level 3 plot
# ---------------------------------------------------------------------------

def plot_level3(data, ct_cfg, dpi=200, fmt="pdf"):
    """100 bp window: REF attribution + Δ attribution."""
    pos = data["pos"]
    chrom = data["chrom"]
    seq_start = get_seq_start(data)
    half = cfg.LEVEL3_WINDOW // 2
    g_start = pos - half
    g_end = pos + half
    z_start = max(0, g_start - seq_start)
    z_end = min(SEQ_LEN, g_end - seq_start)
    g_start = seq_start + z_start
    g_end = seq_start + z_end
    zoom_x = np.arange(g_start, g_end)

    has_shap_ref = data.get("shap_ref") is not None
    has_shap_alt = data.get("shap_alt") is not None

    panels = []
    if has_shap_ref:
        panels.append(("attr_ref", 1.4))
    if has_shap_ref and has_shap_alt:
        panels.append(("attr_delta", 1.4))

    if not panels:
        return None

    fig, axes = plt.subplots(len(panels), 1,
                              figsize=(10, max(3, 1.5 * len(panels))),
                              height_ratios=[h for _, h in panels],
                              sharex=True, constrained_layout=True)
    if len(panels) == 1:
        axes = [axes]
    pm = {n: axes[i] for i, (n, _) in enumerate(panels)}

    xlim = (g_start - 0.5, g_end + 0.5)

    # REF attribution
    if has_shap_ref:
        ax = pm["attr_ref"]
        plot_logo(ax, data["shap_ref"][z_start:z_end], zoom_x)
        ax.set_xlim(*xlim)
        ax.set_ylabel("REF\nattribution", fontsize=8, rotation=0, ha="right", va="center")
        _variant_line(ax, pos)
        _style_ax(ax)

    # Delta attribution
    if has_shap_ref and has_shap_alt:
        ax = pm["attr_delta"]
        delta_attr = data["shap_alt"][z_start:z_end] - data["shap_ref"][z_start:z_end]
        plot_logo(ax, delta_attr, zoom_x)
        ax.set_xlim(*xlim)
        ax.set_ylabel("Δ attribution\nALT−REF", fontsize=8, rotation=0, ha="right", va="center")
        _variant_line(ax, pos)
        _style_ax(ax)

    _format_axis(axes[-1], chrom)
    axes[-1].set_xlim(*xlim)

    meta = data.get("metadata", {})
    log2fc = meta.get("log2fc_mean")
    title = f"{chrom}:{pos:,} {data['ref']}>{data['alt']}  ({ct_cfg.cell_type})"
    if log2fc is not None:
        title += f"  pred log2FC={float(log2fc):.3f}"
    fig.suptitle(title + "  [Level 3]", fontsize=10, fontweight="bold")

    vdir = ct_cfg.variant_dir(cfg.Variant(chrom, pos, data["ref"], data["alt"]))
    out = os.path.join(vdir, "locus_plots", f"level3.{fmt}")
    os.makedirs(os.path.dirname(out), exist_ok=True)
    fig.savefig(out, dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    return out


# ---------------------------------------------------------------------------
# Worker / batch
# ---------------------------------------------------------------------------

def _plot_worker(job):
    snp_id, key, cell_type, chrom, pos, ref, alt, dpi, fmt = job
    t0 = time.time()
    ct_cfg = cfg.CellType(cell_type, key)
    print(f"  {snp_id}  ({cell_type})", flush=True)

    data = load_variant_data(ct_cfg, chrom, pos, ref, alt)
    if data is None:
        return {"variant": snp_id, "level": key, "group": cell_type,
                "status": "MISSING_DATA", "time_s": f"{time.time()-t0:.1f}"}

    paths = {}
    try:
        paths["level1"] = plot_level1(data, ct_cfg, dpi=dpi, fmt=fmt)
        print(f"    L1: {paths['level1']}")
    except Exception as e:
        print(f"    L1 ERROR: {e}", file=sys.stderr)
        paths["level1"] = ""

    try:
        paths["level2"] = plot_level2(data, ct_cfg, dpi=dpi, fmt=fmt)
        print(f"    L2: {paths['level2']}")
    except Exception as e:
        print(f"    L2 ERROR: {e}", file=sys.stderr)
        paths["level2"] = ""

    try:
        paths["level3"] = plot_level3(data, ct_cfg, dpi=dpi, fmt=fmt)
        print(f"    L3: {paths['level3']}")
    except Exception as e:
        print(f"    L3 ERROR: {e}", file=sys.stderr)
        paths["level3"] = ""

    return {"variant": snp_id, "level": key, "group": cell_type,
            "status": "OK", "time_s": f"{time.time()-t0:.1f}",
            **paths}


def main():
    parser = argparse.ArgumentParser(description="050 — Three-level locus plots")
    parser.add_argument("--csv", default=None)
    parser.add_argument("--dpi", type=int, default=200)
    parser.add_argument("--format", default="pdf", choices=["pdf", "png", "svg"])
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()

    csv_path = args.csv
    if csv_path is None:
        latest = cfg.find_latest_batch("010_score")
        if latest:
            csv_path = os.path.join(latest, "summary.csv")
        else:
            csv_path = os.environ.get("INPUT_CSV",
                        os.path.join(cfg.SCRIPT_DIR, "data", "snps", "snps.csv"))

    print(f"Loading: {csv_path}")
    rows = cfg.load_input_csv(csv_path)

    # Deduplicate
    seen = set()
    jobs = []
    for row in rows:
        dkey = (row["snp_id_full"], row["level"], row["group"])
        if dkey in seen:
            continue
        seen.add(dkey)
        ct = cfg.CellType(row["group"], row["level"])
        if not ct.validate():
            continue
        jobs.append((row["snp_id_full"], row["level"], row["group"],
                     row["chrom"], row["pos"], row["ref"], row["alt"],
                     args.dpi, args.format))

    print(f"  {len(jobs)} unique variant×cell-type plots to generate")

    if not jobs:
        print("Nothing to plot.")
        return

    if args.workers <= 1:
        results = [_plot_worker(j) for j in jobs]
    else:
        n = min(args.workers, len(jobs))
        with Pool(n) as pool:
            results = pool.map(_plot_worker, jobs)

    # Batch summary
    batch_dir = cfg.make_batch_dir("050_locus")
    summary_path = os.path.join(batch_dir, "summary.csv")
    if results:
        with open(summary_path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=results[0].keys())
            writer.writeheader()
            writer.writerows(results)

    n_ok = sum(1 for r in results if r["status"] == "OK")
    print(f"\nDone: {n_ok}/{len(results)} plotted. Summary: {summary_path}")


if __name__ == "__main__":
    main()
