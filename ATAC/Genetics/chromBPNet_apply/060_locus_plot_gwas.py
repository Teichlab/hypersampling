#!/usr/bin/env python3
"""
060_locus_plot_gwas.py — GWAS-context locus plots with ChromBPNet
"""

import argparse, csv, json, os, subprocess, sys, time
import numpy as np
import pandas as pd
import pipeline_config as cfg

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams.update({
    'figure.dpi': 300,
    'savefig.dpi': 300,
    'pdf.fonttype': 42,
    'ps.fonttype': 42,
})
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import matplotlib.gridspec as gridspec
from matplotlib.path import Path as MplPath
from matplotlib.textpath import TextPath
from matplotlib.transforms import Affine2D
from matplotlib.font_manager import FontProperties
from matplotlib.ticker import FuncFormatter
from matplotlib.colors import TwoSlopeNorm
import matplotlib.patheffects as pe
import matplotlib.cm as cm

# ── Config ──
GWAS_SUMSTATS_DIR = os.environ.get("GWAS_SUMSTATS_DIR", "")
CREDIBLE_SETS_PARQUET = os.environ.get(
    "CREDIBLE_SETS_PARQUET",
    os.path.join(os.path.dirname(os.path.abspath(__file__)),
                 "data", "credible_sets", "credible_sets.parquet"))
GWAS_L1_WINDOW = int(os.environ.get("GWAS_L1_WINDOW", "500000"))
GWAS_L2_WINDOW = int(os.environ.get("GWAS_L2_WINDOW", "50000"))
GWAS_L3_WINDOW = int(os.environ.get("GWAS_L3_WINDOW", "100"))
P2G_PLOT_FDR = cfg.P2G_PLOT_FDR
P2G_MIN_CORR = cfg.P2G_MIN_CORR

# ── Colours ──
BASES = ["A", "C", "G", "T"]
BASE_COLOURS = {"A": "#109648", "C": "#255C99", "G": "#F7B32B", "T": "#D62839"}
COL_NONSIG   = "#1B3A8C"
COL_CREDIBLE = "#D62839"
COL_INDEX    = "#FFD700"
ALT_COLOUR   = "#D62839"
NEG_COLOUR   = "#4A90D9"
REF_COLOUR   = "#555555"
HIGHLIGHT    = "#B8D4E3"
GENE_BIOTYPES = {"protein_coding", "lincRNA", "lncRNA", "antisense",
    "processed_transcript", "sense_intronic", "sense_overlapping",
    "bidirectional_promoter_lncRNA", "macro_lncRNA"}

# P2G arc colormap: bwr centred on 0
_P2G_CMAP = cm.get_cmap("bwr")
_P2G_NORM = TwoSlopeNorm(vmin=-1, vcenter=0, vmax=1)

def _p2g_colour(corr):
    return _P2G_CMAP(_P2G_NORM(np.clip(corr, -1, 1)))

# ═══════════════════════════════════════════════════════════════════
# Shared helpers
# ═══════════════════════════════════════════════════════════════════
def _style_ax(ax):
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.tick_params(axis="y", labelsize=7)

def _variant_line(ax, pos):
    ax.axvline(pos, color=ALT_COLOUR, lw=1, ls="--", alpha=0.7, zorder=100)

def _highlight_zone(ax, center, half_width):
    ax.axvspan(center - half_width, center + half_width,
               color=HIGHLIGHT, alpha=0.2, zorder=0)

def _format_axis(ax, chrom):
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{int(v):,}"))
    ax.set_xlabel(f"{chrom} position (bp)", fontsize=8)
    ax.tick_params(bottom=True, labelbottom=True)
    ax.spines["bottom"].set_visible(True)

def _hide_x(ax):
    ax.tick_params(bottom=False, labelbottom=False)

# ── Sequence logo ──
def _letter_path(letter, x, y, height, width=1.0):
    fp = FontProperties(family="DejaVu Sans", weight="bold")
    tp = TextPath((0, 0), letter, size=1, prop=fp)
    bbox = tp.get_extents()
    sx = width / max(bbox.width, 1e-6)
    sy = abs(height) / max(bbox.height, 1e-6)
    transform = Affine2D().scale(sx, sy).translate(
        x, y if height > 0 else y + height)
    return mpatches.PathPatch(tp.transformed(transform),
                               facecolor=BASE_COLOURS[letter],
                               edgecolor="none", lw=0)

def plot_logo(ax, scores, positions=None):
    if scores is None or len(scores) == 0:
        ax.text(0.5, 0.5, "No attribution", transform=ax.transAxes,
                ha="center", va="center", fontsize=8, color="0.5"); return
    L = scores.shape[0]
    if positions is None: positions = np.arange(L)
    for i in range(L):
        pos_vals = [(float(scores[i, j]), b) for j, b in enumerate(BASES)
                    if scores[i, j] >= 0]
        neg_vals = [(float(scores[i, j]), b) for j, b in enumerate(BASES)
                    if scores[i, j] < 0]
        pos_vals.sort(key=lambda x: x[0])
        neg_vals.sort(key=lambda x: abs(x[0]))
        y_off = 0.0
        for val, base in pos_vals:
            if abs(val) < 1e-6: continue
            ax.add_patch(_letter_path(base, positions[i]-0.5, y_off, val))
            y_off += val
        y_off = 0.0
        for val, base in neg_vals:
            if abs(val) < 1e-6: continue
            ax.add_patch(_letter_path(base, positions[i]-0.5, y_off+val, -val))
            y_off += val
    ax.set_xlim(positions[0]-1, positions[-1]+1)
    ymax = np.max(np.sum(np.clip(scores, 0, None), axis=1)) * 1.1
    ymin = np.min(np.sum(np.clip(scores, None, 0), axis=1)) * 1.1
    ax.set_ylim(min(ymin, -0.01), max(ymax, 0.01))
    ax.axhline(0, color="grey", lw=0.5, zorder=0)

# ── Coverage helpers ──
def _bw_coverage(bw_path, chrom, start, end):
    import pyBigWig
    bw = pyBigWig.open(bw_path)
    try: vals = bw.values(chrom, start, end)
    finally: bw.close()
    return np.nan_to_num(np.array(vals, dtype=np.float64), nan=0.0)

def _discover_bigwigs(ct_cfg):
    items = (ct_cfg.sibling_bigwigs() if hasattr(ct_cfg, "sibling_bigwigs") else [])
    if not items and os.path.exists(ct_cfg.bigwig_path):
        items = [(ct_cfg.cell_type, ct_cfg.bigwig_path)]
    return [(ct, p) for ct, p in items if os.path.exists(p)]

_cells_cache = None
def _load_cells():
    global _cells_cache
    if _cells_cache is not None: return _cells_cache
    if not os.path.exists(cfg.SCGENETICS_CELLS_CSV):
        _cells_cache = pd.DataFrame(); return _cells_cache
    _cells_cache = pd.read_csv(cfg.SCGENETICS_CELLS_CSV, index_col="barcode")
    return _cells_cache

def compute_allelic_coverage(chrom, pos_0, ref, alt, cell_type,
                             cell_type_key, start, end):
    import pysam
    het_donors = cfg.get_het_donors(chrom, pos_0 + 1, ref, alt)
    if not het_donors: return None, None, 0
    cells = _load_cells()
    if cells.empty or cell_type_key not in cells.columns: return None, None, 0
    ct_barcodes = set(cells.index[cells[cell_type_key] == cell_type])
    ref_cov = np.zeros(end - start, dtype=np.float64)
    alt_cov = np.zeros(end - start, dtype=np.float64)
    n_used = 0
    for donor in het_donors:
        bam_path = os.path.join(cfg.SCGENETICS_BAM_DIR, f"{donor}_atac.bam")
        if not os.path.exists(bam_path): continue
        try: bam = pysam.AlignmentFile(bam_path, "rb")
        except Exception: continue
        donor_had = False
        for read in bam.fetch(chrom, start, end):
            try: cb = read.get_tag("CB")
            except KeyError: continue
            if cb not in ct_barcodes: continue
            if read.reference_start > pos_0 or read.reference_end <= pos_0: continue
            read_pos = None
            for q, r in read.get_aligned_pairs(matches_only=True):
                if r == pos_0: read_pos = q; break
            if read_pos is None or read.query_sequence is None: continue
            base = read.query_sequence[read_pos].upper()
            if base == ref: bucket = ref_cov
            elif base == alt: bucket = alt_cov
            else: continue
            donor_had = True
            fs = max(read.reference_start, start) - start
            fe = min(read.reference_end, end) - start
            if fs < fe: bucket[fs:fe] += 1
        bam.close()
        if donor_had: n_used += 1
    if ref_cov.sum() + alt_cov.sum() == 0: return None, None, 0
    return ref_cov, alt_cov, n_used

# ═══════════════════════════════════════════════════════════════════
# GWAS data loading
# ═══════════════════════════════════════════════════════════════════
def load_sumstats_manifest():
    p = os.path.join(GWAS_SUMSTATS_DIR, "studies.tsv")
    if not os.path.exists(p): return {}
    df = pd.read_csv(p, sep="\t")
    return {row["efo_id"]: row for _, row in df.iterrows()}

def query_sumstats(bgz_path, chrom, start, end):
    if not os.path.exists(bgz_path): return pd.DataFrame()
    try:
        result = subprocess.run(["tabix", bgz_path, f"{chrom}:{start}-{end}"],
                                capture_output=True, text=True, timeout=30)
        if not result.stdout.strip(): return pd.DataFrame()
    except Exception: return pd.DataFrame()
    rows = []
    for line in result.stdout.strip().split("\n"):
        f = line.split("\t")
        if len(f) < 7: continue
        try:
            pval = float(f[6])
            rows.append({"chrom": f[0], "pos": int(f[1]), "ref": f[2], "alt": f[3],
                          "beta": float(f[4]) if f[4] != "." else np.nan,
                          "pval": pval, "neglog10p": min(-np.log10(max(pval, 5e-324)), 350)})
        except (ValueError, IndexError): continue
    return pd.DataFrame(rows)

_cred_cache = None
def load_credible_sets():
    global _cred_cache
    if _cred_cache is not None: return _cred_cache
    if not os.path.exists(CREDIBLE_SETS_PARQUET):
        _cred_cache = pd.DataFrame(); return _cred_cache
    _cred_cache = pd.read_parquet(CREDIBLE_SETS_PARQUET); return _cred_cache

def get_credible_snps_in_region(chrom, start, end, efo_id, study_id=None):
    """Get credible set positions. If study_id given, restrict to that study."""
    cs = load_credible_sets()
    if cs.empty: return set()
    cn = chrom.replace("chr", "")
    m = ((cs["chromosome"] == cn) & (cs["position"] >= start) &
         (cs["position"] <= end) & (cs["efo_id"] == efo_id))
    if study_id is not None:
        m = m & (cs["study_id"] == study_id)
    return set(cs[m]["position"].values)

def get_snp_efo_ids(chrom, pos_1based):
    cs = load_credible_sets()
    if cs.empty: return []
    cn = chrom.replace("chr", "")
    m = (cs["chromosome"] == cn) & (cs["position"] == pos_1based)
    return sorted(cs[m]["efo_id"].unique())

def get_snp_pip(chrom, pos_1based, efo_id):
    cs = load_credible_sets()
    if cs.empty: return None
    cn = chrom.replace("chr", "")
    m = ((cs["chromosome"] == cn) & (cs["position"] == pos_1based) &
         (cs["efo_id"] == efo_id))
    sub = cs[m]
    return float(sub["pip"].max()) if not sub.empty else None

def get_asa_cell_types(snps_csv, snp_id_full):
    rows = cfg.load_input_csv(snps_csv)
    return sorted(set(r["group"] for r in rows if r["snp_id_full"] == snp_id_full))

def load_region_variants(vdir):
    p = os.path.join(vdir, "region_variants.tsv")
    return pd.read_csv(p, sep="\t") if os.path.exists(p) else pd.DataFrame()

# ═══════════════════════════════════════════════════════════════════
# Gene track
# ═══════════════════════════════════════════════════════════════════
def plot_gene_track(ax, chrom, start, end, max_genes=50):
    genes, exons = cfg.load_genes(chrom, start, end)
    ax.set_xlim(start, end); ax.set_yticks([])
    ax.set_ylabel("Genes", fontsize=8, rotation=0, ha="right", va="center")
    if not genes: _style_ax(ax); return
    accepted = {g: v for g, v in genes.items()
                if v.get("gene_type", "protein_coding") in GENE_BIOTYPES}
    if not accepted: accepted = genes
    gl = sorted(accepted.items(), key=lambda x: x[1]["end"]-x[1]["start"], reverse=True)[:max_genes]
    gap = max(3000, (end - start) * 0.012)
    rows = []
    for gn, gi in gl:
        placed = False
        for row in rows:
            if all(gi["start"] > r["end"]+gap or gi["end"] < r["start"]-gap for _, r in row):
                row.append((gn, gi)); placed = True; break
        if not placed: rows.append([(gn, gi)])
    nr = max(len(rows), 1); ax.set_ylim(-0.5, nr-0.5)
    for ri, row in enumerate(rows):
        for gn, gi in row:
            gs = max(gi["start"], start); ge = min(gi["end"], end)
            ax.plot([gs, ge], [ri, ri], color="#333", lw=0.8, alpha=1.0)
            for es, ee in exons.get(gn, []):
                if ee < start or es > end: continue
                ax.add_patch(mpatches.Rectangle((max(es,start), ri-0.2),
                    min(ee,end)-max(es,start), 0.4, facecolor="#333", edgecolor="none", alpha=1.0))
            arrow = ">" if gi["strand"] == "+" else "<"
            ax.text((gs+ge)/2, ri+0.3, f"{gn} {arrow}", fontsize=5.5, ha="center",
                    va="bottom", color="#333", fontstyle="italic",
                    path_effects=[pe.withStroke(linewidth=2, foreground="white")])
    for s in ax.spines.values(): s.set_visible(False)
    _hide_x(ax)

# ═══════════════════════════════════════════════════════════════════
# P2G arcs (bwr colormap for correlation)
# ═══════════════════════════════════════════════════════════════════
def _get_p2g_focal_links(chrom, snp_pos_0, start, end, cell_type, ct_key):
    links = cfg.load_p2g_links(chrom, start, end, cell_type, ct_key)
    return [l for l in links if l["peak_start"] <= snp_pos_0 < l["peak_end"]
            and l["fdr"] < P2G_PLOT_FDR
            and abs(l["correlation"]) >= P2G_MIN_CORR]

def plot_p2g_arcs(ax, chrom, snp_pos_0, start, end, cell_type, ct_key,
                  focal_links, label=None):
    ax.set_xlim(start, end); ax.set_ylim(0, 1); ax.set_yticks([])
    if label:
        ax.set_ylabel(label, fontsize=7, rotation=0, ha="right",
                      va="center", linespacing=1.4)
    if not focal_links:
        for s in ax.spines.values(): s.set_visible(False)
        _hide_x(ax); return
    genes_db, _ = cfg.load_genes(chrom, start-1000000, end+1000000)
    pc = focal_links[0]["peak_center"]
    for link in focal_links:
        corr = link["correlation"]
        colour = _p2g_colour(corr)
        gn = link["gene_name"]
        tss = None
        if gn in genes_db:
            g = genes_db[gn]
            tss = g["start"] if g["strand"] == "+" else g["end"]
        if tss is None and link.get("dist_to_tss") is not None:
            tss = pc + link["dist_to_tss"]
        if tss is None: continue
        outside = tss < start or tss > end
        tss_p = max(start, min(end, tss))
        arc_y = 0.92; mid_x = (pc + tss_p) / 2
        dfrac = abs(tss_p - pc) / max(end - start, 1)
        bow = min(0.88, max(0.65, dfrac * 10))
        verts = [(pc, arc_y), (mid_x, arc_y - bow), (tss_p, arc_y)]
        codes = [MplPath.MOVETO, MplPath.CURVE3, MplPath.CURVE3]
        ax.add_patch(mpatches.PathPatch(MplPath(verts, codes), facecolor="none",
            edgecolor=colour, lw=1.5, capstyle="round", zorder=3))
        if outside:
            d = link.get("dist_to_tss")
            ds = (f" ({abs(d)/1000:.0f}kb)" if d and abs(d) >= 1000
                  else (f" ({abs(d)}bp)" if d else ""))
            ha = "left" if tss < start else "right"
            lx = start if tss < start else end
            off = (end - start) * 0.005 * (1 if ha == "left" else -1)
            ax.text(lx + off, arc_y - bow * 0.5, f"{gn}{ds}",
                    fontsize=6, color=colour, ha=ha, va="center",
                    fontstyle="italic", fontweight="bold",
                    path_effects=[pe.withStroke(linewidth=2, foreground="white")])
    for s in ax.spines.values(): s.set_visible(False)
    _hide_x(ax)

# ═══════════════════════════════════════════════════════════════════
# Level 1
# ═══════════════════════════════════════════════════════════════════
def plot_level1(v, ct, efo_ids, asa_cts, manifest, out_path, snps_csv):
    p1 = v.pos + 1; half = GWAS_L1_WINDOW // 2
    start = p1 - half; end = p1 + half
    n_gwas = max(len(efo_ids), 1)
    p2g_data = {}
    for ac in asa_cts:
        fl = _get_p2g_focal_links(v.chrom, v.pos, start, end, ac, ct.cell_type_key)
        if fl: p2g_data[ac] = fl
    n_p2g = len(p2g_data)
    heights = [2.0]*n_gwas + [2.5] + [1.2]*n_p2g
    fig = plt.figure(figsize=(10, sum(heights)*0.65))
    gs = gridspec.GridSpec(len(heights), 1, height_ratios=heights, hspace=0.12)
    ti = 0
    for efo_id in (efo_ids if efo_ids else [""]):
        ax = fig.add_subplot(gs[ti]); ti += 1
        si = manifest.get(efo_id, {}); bgz = si.get("sumstats_path", "")
        tn = si.get("trait", efo_id)
        ss = (query_sumstats(bgz, v.chrom, start, end)
              if bgz and os.path.exists(bgz) else pd.DataFrame())
        study_id = si.get("study_id", None)
        cred = get_credible_snps_in_region(v.chrom, start, end, efo_id, study_id=study_id)
        ax.set_xlim(start, end)
        sid = si.get("study_id", "")
        ax.set_ylabel(f"{tn[:35]}\n{efo_id}\n{sid}\n-log10(p)", fontsize=6.5,
                      rotation=0, ha="right", va="center")
        if not ss.empty:
            nc = ss[~ss["pos"].isin(cred)]
            ax.scatter(nc["pos"], nc["neglog10p"], s=6, color=COL_NONSIG,
                       alpha=1, zorder=2, edgecolors="none", rasterized=True)
            cr = ss[ss["pos"].isin(cred)]
            if not cr.empty:
                ax.scatter(cr["pos"], cr["neglog10p"], s=16, color=COL_INDEX,
                           alpha=1, zorder=3, edgecolors="none")
        # Index SNP label (1-based)
        pip = get_snp_pip(v.chrom, p1, efo_id)
        pip_str = f", PIP {pip:.2f}" if pip is not None else ""
        chrom_num = v.chrom.replace("chr", "")
        label_str = f"({chrom_num}_{p1}_{v.ref}_{v.alt}{pip_str})"
        if not ss.empty:
            idx_row = ss[ss["pos"] == p1]
            if not idx_row.empty:
                iy = idx_row.iloc[0]["neglog10p"]
                ax.annotate(label_str, (p1, iy), xytext=(8, 8),
                            textcoords="offset points", fontsize=5.5,
                            color="#333", fontstyle="italic",
                            path_effects=[pe.withStroke(linewidth=2,
                                                        foreground="white")])
        _highlight_zone(ax, p1, GWAS_L2_WINDOW // 2)
        _variant_line(ax, p1); _style_ax(ax); _hide_x(ax)
    ax_g = fig.add_subplot(gs[ti]); ti += 1
    plot_gene_track(ax_g, v.chrom, start, end)
    for ac in sorted(p2g_data.keys()):
        ax_p = fig.add_subplot(gs[ti]); ti += 1
        plot_p2g_arcs(ax_p, v.chrom, v.pos, start, end, ac, ct.cell_type_key,
                      p2g_data[ac], label=f"P2G\n{ac}")
    bottom = fig.axes[-1]
    _format_axis(bottom, v.chrom); bottom.set_xlim(start, end)
    fig.suptitle(f"{v.chrom}:{p1:,} {v.ref}>{v.alt}  ({ct.cell_type})  [Level 1]",
                 fontsize=11, fontweight="bold", y=0.98)
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)

# ═══════════════════════════════════════════════════════════════════
# Level 2
# ═══════════════════════════════════════════════════════════════════
def plot_level2(v, ct, efo_ids, manifest, out_path):
    p1 = v.pos + 1; half = GWAS_L2_WINDOW // 2
    start = p1 - half; end = p1 + half
    bigwigs = _discover_bigwigs(ct); focal = ct.cell_type
    bw_covs = {}; focal_cov = None
    for cn, bp in bigwigs:
        try: cov = _bw_coverage(bp, v.chrom, start, end)
        except: cov = np.zeros(end - start)
        bw_covs[cn] = cov
        if cn == focal: focal_cov = cov
    if focal_cov is None and bw_covs:
        focal = list(bw_covs.keys())[0]; focal_cov = bw_covs[focal]
    def _corr(a, b):
        if np.std(a)==0 or np.std(b)==0: return -2.0
        return float(np.corrcoef(a, b)[0, 1])
    others = [c for c in bw_covs if c != focal]
    others.sort(key=lambda c: _corr(bw_covs[c], focal_cov))
    ordered = others + ([focal] if focal in bw_covs else [])
    bw_ymax = max((np.max(c) for c in bw_covs.values() if c.size), default=1.0) or 1.0
    efo = efo_ids[0] if efo_ids else ""
    si = manifest.get(efo, {}); tn = si.get("trait", "")
    heights = [0.4]*len(ordered) + [2.0]
    fig, axes = plt.subplots(len(heights), 1,
        figsize=(8.5, max(3, sum(heights)*0.7)),
        height_ratios=heights, sharex=True, constrained_layout=True)
    if len(heights) == 1: axes = [axes]
    x_bw = np.arange(start, end)
    l3_half = GWAS_L3_WINDOW // 2
    for i, cn in enumerate(ordered):
        ax = axes[i]; cov = bw_covs[cn]
        ax.fill_between(x_bw, cov, color="#444", alpha=0.55, lw=0)
        ax.plot(x_bw, cov, color="#444", lw=0.5, alpha=0.8)
        ax.set_ylabel(cn[:28], fontsize=6.5, rotation=0, ha="right", va="center")
        ax.set_ylim(0, bw_ymax*1.05)
        _highlight_zone(ax, p1, l3_half)
        _variant_line(ax, p1); _style_ax(ax); _hide_x(ax)
    ax_sc = axes[-1]; ax_sc.set_xlim(start, end)
    bgz = si.get("sumstats_path", "")
    ss = (query_sumstats(bgz, v.chrom, start, end)
          if bgz and os.path.exists(bgz) else pd.DataFrame())
    vdir = ct.variant_dir(v); rv = load_region_variants(vdir)
    # Credible set positions for edge colouring
    study_id = si.get("study_id", None)
    cred_pos = get_credible_snps_in_region(v.chrom, start, end, efo, study_id=study_id)

    has_pred = False
    if not ss.empty and not rv.empty:
        pcol = "pos_1based" if "pos_1based" in rv.columns else "pos"
        merged = ss.merge(rv, left_on="pos", right_on=pcol, how="inner",
                          suffixes=("", "_cbp"))
        if not merged.empty and "pred_log2fc" in merged.columns:
            has_pred = True
            # Plot unscored GWAS SNPs as grey background dots
            unscored = ss[~ss["pos"].isin(merged["pos"])]
            if not unscored.empty:
                ax_sc.scatter(unscored["pos"], unscored["neglog10p"],
                    s=6, color="#CCCCCC", alpha=0.6, zorder=1,
                    edgecolors="none", rasterized=True, label="No prediction")
            l2fc = merged["pred_log2fc"].astype(float).values
            norm = TwoSlopeNorm(vmin=-0.5, vcenter=0, vmax=0.5)
            # Edge colour: gold for credible set, black otherwise
            edge_cols = [COL_INDEX if p in cred_pos else "black"
                         for p in merged["pos"].values]
            edge_widths = [1.0 if p in cred_pos else 0.3
                           for p in merged["pos"].values]
            ni = merged[merged["pos"] != p1]
            ni_edges = [COL_INDEX if p in cred_pos else "black"
                        for p in ni["pos"].values]
            ni_widths = [1.0 if p in cred_pos else 0.3
                         for p in ni["pos"].values]
            sc = ax_sc.scatter(ni["pos"], ni["neglog10p"],
                c=ni["pred_log2fc"].astype(float), cmap="coolwarm", norm=norm,
                s=18, alpha=1.0, zorder=3, edgecolors=ni_edges,
                linewidths=ni_widths, rasterized=True)
            idx = merged[merged["pos"] == p1]
            if not idx.empty:
                ax_sc.scatter(idx["pos"], idx["neglog10p"],
                    c=idx["pred_log2fc"].astype(float), cmap="coolwarm", norm=norm,
                    s=50, alpha=1.0, zorder=5, edgecolors=COL_INDEX,
                    linewidths=1.0, clip_on=False)
            cbar = fig.colorbar(sc, ax=ax_sc, shrink=0.6, pad=0.02, aspect=15)
            cbar.set_label("Predicted ATAC log₂FC", fontsize=7)
    if not has_pred and not ss.empty:
        ax_sc.scatter(ss["pos"], ss["neglog10p"], s=8, color=COL_NONSIG,
                      alpha=1.0, zorder=2, edgecolors="black", linewidths=0.2)
    if not ss.empty:
        ax_sc.set_ylim(bottom=0, top=ss["neglog10p"].max() * 1.15)
    ax_sc.axvline(p1, color=ALT_COLOUR, lw=1, ls="--", alpha=0.3, zorder=4)
    sid = si.get("study_id", "")
    ax_sc.set_ylabel(f"{tn[:30]}\n{efo}\n{sid}\n-log10(p)",
                      fontsize=6.5, rotation=0, ha="right", va="center")
    _style_ax(ax_sc); _format_axis(axes[-1], v.chrom)
    fig.suptitle(f"{v.chrom}:{p1:,} {v.ref}>{v.alt}  ({ct.cell_type})"
                 f" — {tn[:40]}  [Level 2]", fontsize=10, fontweight="bold")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)

# ═══════════════════════════════════════════════════════════════════
# Level 3
# ═══════════════════════════════════════════════════════════════════
def plot_level3(v, ct, out_path):
    vdir = ct.variant_dir(v); p1 = v.pos + 1; half = GWAS_L3_WINDOW // 2
    meta_path = os.path.join(vdir, "metadata.json")
    if not os.path.exists(meta_path): return False
    with open(meta_path) as f: meta = json.load(f)
    seq_start = meta.get("seq_start", v.pos - cfg.INPUT_LEN // 2)
    var_idx = meta.get("var_idx_in_seq", cfg.INPUT_LEN // 2)
    g_start = v.pos - half; g_end = v.pos + half

    panels = []
    # 1. Allelic ATAC pileup (REF + ALT superimposed)
    ref_cov, alt_cov, n_het = compute_allelic_coverage(
        v.chrom, v.pos, v.ref, v.alt, ct.cell_type, ct.cell_type_key,
        g_start, g_end)
    has_allelic = ref_cov is not None
    if has_allelic:
        panels.append(("allelic_pileup", 0.8))
        panels.append(("delta_atac", 0.8))
    # 2. Predicted delta
    has_prof = (os.path.exists(os.path.join(vdir, "ref_profile.npy")) and
                os.path.exists(os.path.join(vdir, "alt_profile.npy")))
    if has_prof:
        ref_prof = np.load(os.path.join(vdir, "ref_profile.npy"))
        alt_prof = np.load(os.path.join(vdir, "alt_profile.npy"))
        pl = len(ref_prof); po = (cfg.INPUT_LEN - pl) // 2
        ps = g_start - (seq_start + po); pe_ = g_end - (seq_start + po)
        ps = max(0, ps); pe_ = min(pl, pe_)
        if pe_ > ps: panels.append(("delta_pred", 0.8))
    # 3/4. Attributions
    has_attr = (os.path.exists(os.path.join(vdir, "shap_ref_projected.npy")) and
                os.path.exists(os.path.join(vdir, "shap_alt_projected.npy")))
    if has_attr: panels.extend([("attr_ref", 1.4), ("attr_delta", 1.4)])
    if not panels: return False

    fig, axes = plt.subplots(len(panels), 1,
        figsize=(10, max(3, sum(h for _, h in panels)*1.1)),
        height_ratios=[h for _, h in panels], constrained_layout=True)
    if len(panels) == 1: axes = [axes]
    pm = {n: axes[i] for i, (n, _) in enumerate(panels)}
    x_cov = np.arange(g_start, g_end)

    # 1a. Allelic ATAC pileup (superimposed REF/ALT)
    if has_allelic:
        ax = pm["allelic_pileup"]
        ax.bar(x_cov, ref_cov, width=1, color=REF_COLOUR, alpha=0.35,
               edgecolor="none", label="REF")
        ax.bar(x_cov, alt_cov, width=1, color=ALT_COLOUR, alpha=0.25,
               edgecolor="none", label="ALT")
        ax.set_xlim(g_start, g_end)
        ax.set_ylabel(f"Allelic ATAC\n(counts)", fontsize=7, rotation=0,
                      ha="right", va="center")
        ax.legend(fontsize=6, loc="upper right", frameon=False,
                  title=f"{n_het} het donors", title_fontsize=5)
        _variant_line(ax, v.pos); _style_ax(ax); _hide_x(ax)

    # 1b. Delta allelic ATAC
    if has_allelic:
        ax = pm["delta_atac"]
        da = alt_cov - ref_cov
        cols = [ALT_COLOUR if d >= 0 else NEG_COLOUR for d in da]
        ax.bar(x_cov, da, width=1, color=cols, alpha=0.5, edgecolor="none")
        ax.axhline(0, color="grey", lw=0.5)
        ax.set_xlim(g_start, g_end)
        ax.set_ylabel(f"∆ ATAC Observed\n{n_het} het donors\n(counts)",
                      fontsize=7, rotation=0, ha="right", va="center")
        _variant_line(ax, v.pos); _style_ax(ax); _hide_x(ax)

    # 2. Predicted delta (bar chart)
    if has_prof and "delta_pred" in pm:
        ax = pm["delta_pred"]
        delta = alt_prof[ps:pe_] - ref_prof[ps:pe_]
        xp = np.arange(seq_start + po + ps, seq_start + po + pe_)
        cols = [ALT_COLOUR if d >= 0 else NEG_COLOUR for d in delta]
        ax.bar(xp, delta, width=1, color=cols, alpha=0.5, edgecolor="none")
        ax.axhline(0, color="grey", lw=0.5)
        ax.set_xlim(g_start, g_end)
        ax.set_ylabel("∆ ATAC Predicted\n(log₂FC)", fontsize=7,
                      rotation=0, ha="right", va="center")
        _variant_line(ax, v.pos); _style_ax(ax); _hide_x(ax)

    # 3/4. Attributions
    if has_attr:
        sr = np.load(os.path.join(vdir, "shap_ref_projected.npy"))
        sa = np.load(os.path.join(vdir, "shap_alt_projected.npy"))
        a_s = g_start - seq_start; a_e = g_end - seq_start
        a_s = max(0, a_s); a_e = min(cfg.INPUT_LEN, a_e)
        zx = np.arange(seq_start + a_s, seq_start + a_e)
        ax = pm["attr_ref"]; plot_logo(ax, sr[a_s:a_e], zx)
        ax.set_xlim(g_start, g_end)
        ax.set_ylabel("REF\nattribution", fontsize=7, rotation=0,
                      ha="right", va="center")
        _variant_line(ax, v.pos); _style_ax(ax); _hide_x(ax)
        ax = pm["attr_delta"]
        plot_logo(ax, sa[a_s:a_e] - sr[a_s:a_e], zx)
        ax.set_xlim(g_start, g_end)
        ax.set_ylabel("∆ attribution\nALT−REF", fontsize=7, rotation=0,
                      ha="right", va="center")
        _variant_line(ax, v.pos); _style_ax(ax)
    _format_axis(axes[-1], v.chrom)
    log2fc = meta.get("log2fc_mean")
    l2fc_str = f"  log₂FC {log2fc:+.2f}" if log2fc is not None else ""
    fig.suptitle(f"{v.chrom}:{p1:,} {v.ref}>{v.alt}  ({ct.cell_type}){l2fc_str}  [Level 3]",
                 fontsize=10, fontweight="bold")
    os.makedirs(os.path.dirname(out_path), exist_ok=True)
    fig.savefig(out_path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig); return True

# ═══════════════════════════════════════════════════════════════════
# Worker + Main
# ═══════════════════════════════════════════════════════════════════
def process_variant(row, snps_csv, manifest):
    v = cfg.Variant(row["chrom"], row["pos"], row["ref"], row["alt"])
    ct = cfg.CellType(row["group"], row["level"])
    pd_ = os.path.join(ct.variant_dir(v), "gwas_locus_plots")
    os.makedirs(pd_, exist_ok=True)
    p1 = v.pos + 1
    res = {"snp_id_full": row["snp_id_full"], "level": row["level"], "group": row["group"]}
    efo_ids = [e for e in get_snp_efo_ids(v.chrom, p1) if e in manifest]
    if not efo_ids:
        fb = row.get("efo_id", "")
        if fb and fb in manifest: efo_ids = [fb]
    asa_cts = get_asa_cell_types(snps_csv, row["snp_id_full"])
    for lvl, func, args in [
        ("level1", plot_level1, (v, ct, efo_ids, asa_cts, manifest,
                                 os.path.join(pd_, "gwas_level1.pdf"), snps_csv)),
        ("level2", plot_level2, (v, ct, efo_ids, manifest,
                                 os.path.join(pd_, "gwas_level2.pdf"))),
        ("level3", plot_level3, (v, ct, os.path.join(pd_, "gwas_level3.pdf")))]:
        try:
            r = func(*args)
            res[lvl] = ("OK" if (lvl != "level3" or r) else "MISSING_DATA")
        except Exception as e:
            import traceback; traceback.print_exc()
            res[lvl] = f"FAIL: {e}"
    return res

def main():
    parser = argparse.ArgumentParser(description="060 - GWAS locus plots")
    parser.add_argument("--csv", default=None)
    args = parser.parse_args()
    csv_path = args.csv or os.environ.get(
        "INPUT_CSV", os.path.join(cfg.SCRIPT_DIR, "data", "snps", "snps.csv"))
    print("="*60); print("  060: GWAS Locus Plots"); print("="*60)
    print(f"  Input CSV:     {csv_path}")
    print(f"  Sumstats dir:  {GWAS_SUMSTATS_DIR}")
    print(f"  Credible sets: {CREDIBLE_SETS_PARQUET}")
    print(f"  Windows:       L1={GWAS_L1_WINDOW/1000:.0f}kb  "
          f"L2={GWAS_L2_WINDOW/1000:.0f}kb  L3={GWAS_L3_WINDOW}bp"); print()
    manifest = load_sumstats_manifest()
    if not manifest: print("ERROR: no manifest", file=sys.stderr); sys.exit(1)
    print(f"  Summary stats: {len(manifest)} traits")
    for e, i in manifest.items(): print(f"    {e}: {i.get('trait','?')}")
    print()
    cs = load_credible_sets()
    print(f"  Credible sets: {len(cs):,} rows" if not cs.empty
          else "  WARNING: no credible sets"); print()
    rows = cfg.load_input_csv(csv_path); print(f"  Input rows: {len(rows)}")
    seen = set(); jobs = []
    for r in rows:
        k = (r["chrom"], r["pos"], r["ref"], r["alt"], r["level"], r["group"])
        if k not in seen: seen.add(k); jobs.append(r)
    print(f"  Unique pairs: {len(jobs)}\n")
    results = []; t0 = time.time()
    for i, row in enumerate(jobs):
        d = f"{row['chrom']}:{row['pos']+1:,} ({row['group']})"
        print(f"  [{i+1}/{len(jobs)}] {d} ...", end="", flush=True)
        t1 = time.time(); r = process_variant(row, csv_path, manifest)
        st = " | ".join(f"L{k[-1]}={r[k]}" for k in ["level1","level2","level3"])
        print(f" {st} ({time.time()-t1:.1f}s)"); results.append(r)
    if results:
        bd = cfg.make_batch_dir("060_gwas_locus"); sp = os.path.join(bd, "summary.csv")
        with open(sp, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=results[0].keys())
            w.writeheader(); w.writerows(results)
        print(f"\nSummary: {sp}")
    n_ok = sum(1 for r in results if r.get("level1") == "OK")
    print(f"\nDone: {n_ok}/{len(results)} plotted in {time.time()-t0:.0f}s")

if __name__ == "__main__":
    main()
