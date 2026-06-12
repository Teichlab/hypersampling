#!/usr/bin/env python3
"""
025_motif_match.py — Match disrupted motif with TOMTOM + TF expression
=======================================================================

For each variant, extracts the attribution-derived motif around the SNP,
runs TOMTOM against the configured motif database, and looks up the
expression of matched TFs in the GEX h5ad.

Depends on 020 (attribution scores).

Usage:
    source config.sh
    python 025_motif_match.py
    python 025_motif_match.py --exclude-prefixes yetfasco,jolma

Outputs:
    Per variant: results/<key>/<ct>/variants/<label>/
        motif_query.meme             query motif (attribution-derived PWM)
        tf_expression.tsv            matched-TF expression across cell types

        tomtom_results/              all TOMTOM outputs:
            tomtom_raw.tsv               unfiltered MEME suite output
            tomtom_filtered.tsv          prefix- and SNP-overlap-filtered
            tomtom_tophits.tsv           strict E-value threshold matches
            tomtom_rank_plot.png/pdf     rank scatter plot
            query.png/pdf               attribution-derived query motif logo
            match_1.png/pdf              logo for top match (with TF name)
            match_2.png/pdf              logo for 2nd match
            match_3.png/pdf              logo for 3rd match

    Batch summary: results/025_motif/batch/<timestamp>/summary.csv
        Enriched with pred_log2fc, observed_alt_frac, motif_width,
        top TF expression in the relevant cell type.
"""

import argparse
import csv
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
from collections import defaultdict

import numpy as np

import pipeline_config as cfg

# Force unbuffered stdout so SLURM logs appear in real time
sys.stdout.reconfigure(line_buffering=True)
sys.stderr.reconfigure(line_buffering=True)


# ---------------------------------------------------------------------------
# Motif extraction from attribution scores
# ---------------------------------------------------------------------------

def extract_motif_pwm(shap_ref, shap_alt, ohe_ref, ohe_alt, var_idx, window=20,
                      trim_motif=True, min_trim_len=8, max_trim_len=25,
                      ic_frac=0.15):
    """
    Extract a PWM from attribution scores around the variant.

    Uses the REF attribution as the base motif, and trims to the high-
    information-content region around the variant to produce a compact
    query suitable for TOMTOM (typically 8–25 bp).

    Parameters
    ----------
    trim_motif : bool
        If True, trim PWM to the region where per-position information
        content exceeds `ic_frac` × max IC.  This keeps TOMTOM fast and
        produces better matches.
    min_trim_len / max_trim_len : int
        Bounds on trimmed motif length.
    ic_frac : float
        Fraction of peak IC used as the trimming threshold.

    Returns an (L, 4) PWM suitable for MEME format.
    """
    L = shap_ref.shape[0]
    start = max(0, var_idx - window)
    end = min(L, var_idx + window + 1)

    # Use projected attributions (shap × ohe)
    ref_proj = shap_ref[start:end]

    # Convert to information-content-weighted position probability matrix
    # Use softmax of positive attribution as probability
    ref_scores = ref_proj.copy()
    ref_scores = np.clip(ref_scores, 0, None)

    # Add small pseudocount and normalise to probabilities per position
    pwm = ref_scores + 1e-6
    row_sums = pwm.sum(axis=1, keepdims=True)
    pwm = pwm / row_sums

    if not trim_motif:
        return pwm, start, end

    # ── Trim to high-IC region ──
    # Information content per position (bits, max 2 for DNA)
    ic = 2.0 + np.sum(pwm * np.log2(pwm + 1e-10), axis=1)
    ic = np.clip(ic, 0, 2)

    # Also weight by disruption signal (delta between REF and ALT)
    alt_proj = shap_alt[start:end]
    delta = np.abs(ref_proj - alt_proj).sum(axis=1)
    combined = ic + delta / (delta.max() + 1e-10) * ic.max()

    threshold = ic_frac * combined.max()
    above = np.where((combined > threshold) & (ic > 0.1))[0]

    if len(above) >= min_trim_len:
        trim_start = max(0, above[0])
        trim_end = min(len(pwm), above[-1] + 1)

        # Enforce length bounds
        mid = (trim_start + trim_end) // 2
        cur_len = trim_end - trim_start
        if cur_len < min_trim_len:
            half = min_trim_len // 2
            trim_start = max(0, mid - half)
            trim_end = min(len(pwm), trim_start + min_trim_len)
        elif cur_len > max_trim_len:
            half = max_trim_len // 2
            trim_start = max(0, mid - half)
            trim_end = min(len(pwm), trim_start + max_trim_len)

        pwm = pwm[trim_start:trim_end]
        start = start + trim_start
        end = start + pwm.shape[0]

    return pwm, start, end


def write_meme_file(pwm, motif_name, out_path):
    """Write a PWM in MEME minimal format."""
    with open(out_path, "w") as f:
        f.write("MEME version 5\n\n")
        f.write("ALPHABET= ACGT\n\n")
        f.write("strands: + -\n\n")
        f.write("Background letter frequencies\n")
        f.write("A 0.25 C 0.25 G 0.25 T 0.25\n\n")
        f.write(f"MOTIF {motif_name}\n")
        f.write(f"letter-probability matrix: alength= 4 w= {pwm.shape[0]}\n")
        for row in pwm:
            f.write(f" {row[0]:.6f}  {row[1]:.6f}  {row[2]:.6f}  {row[3]:.6f}\n")
        f.write("\n")


# ---------------------------------------------------------------------------
# MEME database parsing
# ---------------------------------------------------------------------------

def parse_meme_db(meme_path):
    """
    Parse a MEME-format motif database file.
    Returns dict: {motif_id: np.array of shape (W, 4)}.
    """
    motifs = {}
    current_id = None
    current_rows = []
    reading_matrix = False

    with open(meme_path) as f:
        for line in f:
            line = line.rstrip()
            if line.startswith("MOTIF"):
                # Save previous motif
                if current_id and current_rows:
                    motifs[current_id] = np.array(current_rows, dtype=np.float64)
                parts = line.split()
                current_id = parts[1] if len(parts) >= 2 else None
                current_rows = []
                reading_matrix = False
            elif line.startswith("letter-probability matrix"):
                reading_matrix = True
            elif reading_matrix and line.strip():
                vals = line.strip().split()
                try:
                    row = [float(v) for v in vals[:4]]
                    if len(row) == 4:
                        current_rows.append(row)
                except ValueError:
                    reading_matrix = False
            elif reading_matrix and not line.strip():
                reading_matrix = False

    # Save last motif
    if current_id and current_rows:
        motifs[current_id] = np.array(current_rows, dtype=np.float64)

    return motifs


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
# Motif logo comparison figure
# ---------------------------------------------------------------------------

def _pwm_to_ic_df(pwm):
    """Convert a (W, 4) PWM to an information-content DataFrame for logomaker."""
    import pandas as pd
    ic = 2.0 + np.sum(pwm * np.log2(pwm + 1e-10), axis=1, keepdims=True)
    ic = np.clip(ic, 0, 2)
    ic_matrix = pwm * ic
    return pd.DataFrame(ic_matrix, columns=["A", "C", "G", "T"])


def _draw_logo(ax, pwm, title=""):
    """Draw a sequence logo on the given axes using logomaker."""
    import logomaker
    df = _pwm_to_ic_df(pwm)
    logomaker.Logo(df, ax=ax, color_scheme="classic",
                   font_name="DejaVu Sans Mono")
    ax.set_ylim(0, 2.2)
    ax.set_ylabel("bits", fontsize=9)
    ax.set_title(title, fontsize=9, fontweight="bold")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)


def plot_query_logo(query_pwm, out_path):
    """Plot the attribution-derived query motif as a single sequence logo."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(max(6, query_pwm.shape[0] * 0.35), 2.5))
    _draw_logo(ax, query_pwm, title="Query (attribution-derived)")
    fig.savefig(out_path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def plot_match_logo(target_pwm, target_id, human_name, offset, orientation,
                    pvalue, out_path):
    """
    Plot a single target (database) motif logo with human-readable title.

    Parameters
    ----------
    target_pwm : np.ndarray
        (W, 4) position-weight matrix from the motif database.
    target_id : str
        Database motif identifier (e.g. 'jaspar__MA0489.2').
    human_name : str
        Human-readable label (e.g. 'Atf1/2/3/4/7, Bach1/2, Batf3 (+22)').
    offset, orientation : int, str
        TOMTOM alignment parameters.
    pvalue : float
        TOMTOM p-value.
    out_path : str
        Output file path.
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # Reverse-complement target if needed
    if orientation == "-":
        target_pwm = target_pwm[::-1, ::-1].copy()

    fig, ax = plt.subplots(figsize=(max(6, target_pwm.shape[0] * 0.35), 2.5))
    _draw_logo(ax, target_pwm, title=f"{human_name}  (p={pvalue:.1e})")
    ax.set_xlabel(f"{target_id}\n"
                  f"TOMTOM offset: {offset}  orientation: {orientation}",
                  fontsize=7, color="#666666")
    fig.savefig(out_path, dpi=150, bbox_inches="tight", facecolor="white")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Rank scatter plot
# ---------------------------------------------------------------------------

def plot_rank_scatter(matches, id_to_name, out_path, n_labels=5,
                      q_thresh=0.05, title="Disrupted motif identity",
                      figsize=(5, 5), label_fontsize=12):
    """
    Rank scatter plot of TOMTOM matches: rank on x, −log₁₀(p) on y.

    Top hits (q < q_thresh) are red; the first `n_labels` unique labels
    are annotated with human-readable TF names from id_to_name.

    Parameters
    ----------
    matches : list of dict
        TOMTOM matches (must have 'target_id', 'p_value', 'q_value').
    id_to_name : dict
        {motif_id: human_readable_label} from parse_meme_names().
    out_path : str
        Output file path (.pdf or .png).
    """
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    if not matches:
        return

    # Build rows sorted by p-value with rank
    rows = sorted(matches, key=lambda m: m["p_value"])
    for i, r in enumerate(rows):
        r["_rank"] = i + 1
        pv = r["p_value"]
        r["_nlp"] = -math.log10(pv) if pv > 0 else 0
        r["_label"] = id_to_name.get(r["target_id"], r["target_id"])

    # Pick top n_labels unique labels, only from significant hits
    seen = set()
    label_rows = []
    for r in rows:
        if r["q_value"] >= q_thresh:
            break  # sorted by p-value, so no more significant hits beyond here
        if r["_label"] not in seen:
            seen.add(r["_label"])
            label_rows.append(r)
        if len(label_rows) >= n_labels:
            break

    fig, ax = plt.subplots(figsize=figsize)

    ranks = [r["_rank"] for r in rows]
    yvals = [r["_nlp"] for r in rows]

    gray_idx = [i for i, r in enumerate(rows) if r["q_value"] >= q_thresh]
    red_idx  = [i for i, r in enumerate(rows) if r["q_value"] < q_thresh]

    ax.scatter([ranks[i] for i in gray_idx],
               [yvals[i] for i in gray_idx],
               c="#B0B8C4", s=12, alpha=0.4, edgecolors="none", zorder=2,
               label=f"q ≥ {q_thresh}")
    ax.scatter([ranks[i] for i in red_idx],
               [yvals[i] for i in red_idx],
               c="#DC2626", s=30, alpha=0.85, edgecolors="#7F1D1D",
               linewidths=0.4, zorder=3,
               label=f"q < {q_thresh}")

    # Annotate labels — evenly stagger, arrow anchored at text left edge
    if label_rows:
        y_min = min(yvals)
        y_max = max(yvals)
        x_max = max(ranks)
        y_span = y_max - y_min
        n = len(label_rows)
        label_y_positions = [
            y_max - i * (y_span * 0.7) / max(n - 1, 1) for i in range(n)
        ]
        label_x_pos = x_max * 0.38

        for r, text_y in zip(label_rows, label_y_positions):
            ax.annotate(
                r["_label"],
                xy=(r["_rank"], r["_nlp"]),
                xytext=(label_x_pos, text_y),
                fontsize=label_fontsize, color="#1E293B", fontweight="medium",
                ha="left", va="center",
                arrowprops=dict(
                    arrowstyle="-", color="#94A3B8", lw=0.5,
                    relpos=(0, 0.5),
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


# ---------------------------------------------------------------------------
# TOMTOM
# ---------------------------------------------------------------------------

def run_tomtom(query_meme, db_meme, out_dir, pvalue_thresh=0.05, timeout=300):
    """Run TOMTOM and return parsed results."""
    os.makedirs(out_dir, exist_ok=True)
    cmd = [
        "tomtom",
        "-no-ssc",
        "-oc", out_dir,
        "-min-overlap", "5",
        "-thresh", str(pvalue_thresh),
        "-evalue",
        query_meme,
        db_meme,
    ]
    try:
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=timeout)
        if result.returncode != 0:
            print(f"    TOMTOM warning: {result.stderr.strip()[:200]}")
    except FileNotFoundError:
        print("    ERROR: tomtom not found. Install MEME suite.", file=sys.stderr)
        return []
    except subprocess.TimeoutExpired:
        print(f"    ERROR: TOMTOM timed out ({timeout}s)")
        return []

    # Rename raw MEME suite output to tomtom_raw.tsv
    raw_meme_path = os.path.join(out_dir, "tomtom.tsv")
    raw_renamed = os.path.join(out_dir, "tomtom_raw.tsv")
    if os.path.exists(raw_meme_path):
        os.rename(raw_meme_path, raw_renamed)

    # Parse results from the renamed file
    if not os.path.exists(raw_renamed):
        return []

    matches = []
    with open(raw_renamed) as f:
        reader = csv.DictReader(f, delimiter="\t")
        for row in reader:
            if row.get("Query_ID", "").startswith("#"):
                continue
            try:
                matches.append({
                    "target_id": row.get("Target_ID", ""),
                    "target_name": row.get("Target_Name", row.get("Target_ID", "")),
                    "p_value": float(row.get("p-value", 1)),
                    "e_value": float(row.get("E-value", 1)),
                    "q_value": float(row.get("q-value", 1)),
                    "overlap": int(row.get("Overlap", 0)),
                    "offset": int(row.get("Optimal_offset", 0)),
                    "orientation": row.get("Orientation", ""),
                })
            except (ValueError, KeyError):
                continue

    return matches


def filter_matches(matches, exclude_prefixes=None, evalue_thresh=None,
                   snp_idx_in_query=None):
    """
    Filter TOMTOM matches by prefix exclusion, E-value, and SNP overlap.

    Parameters
    ----------
    matches : list of dict
        Parsed TOMTOM matches from run_tomtom().
    exclude_prefixes : list of str or None
        Remove matches whose target_id starts with any of these prefixes.
        E.g. ["yetfasco"] to drop yeast motifs.
    evalue_thresh : float or None
        If set, keep only matches with e_value < this threshold.
    snp_idx_in_query : int or None
        Position of the GWAS SNP within the query motif (0-based).
        If set, only matches whose aligned region covers this position
        are kept. This removes matches driven by flanking sequence
        that do not overlap the causal variant.

    Returns
    -------
    list of dict — filtered matches, same format as input.
    """
    filtered = matches
    if exclude_prefixes:
        n_before = len(filtered)
        filtered = [m for m in filtered
                    if not any(m["target_id"].startswith(p) for p in exclude_prefixes)]
        n_dropped = n_before - len(filtered)
        if n_dropped > 0:
            print(f"    Excluded {n_dropped} match(es) by prefix filter "
                  f"({', '.join(exclude_prefixes)})")
    if snp_idx_in_query is not None:
        n_before = len(filtered)
        kept = []
        for m in filtered:
            # The aligned region in query coordinates runs from
            # max(0, -offset) for `overlap` positions.
            aligned_start = max(0, -m["offset"])
            aligned_end = aligned_start + m["overlap"] - 1
            if aligned_start <= snp_idx_in_query <= aligned_end:
                kept.append(m)
        n_dropped = n_before - len(kept)
        if n_dropped > 0:
            print(f"    Excluded {n_dropped} match(es) not overlapping SNP "
                  f"(query pos {snp_idx_in_query})")
        filtered = kept
    if evalue_thresh is not None:
        filtered = [m for m in filtered if m["e_value"] < evalue_thresh]
    return filtered


def _write_matches_tsv(matches, out_path):
    """Write a list of match dicts to a TSV file."""
    cols = ["target_id", "target_name", "p_value", "e_value",
            "q_value", "overlap", "offset", "orientation"]
    with open(out_path, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=cols, delimiter="\t",
                                extrasaction="ignore")
        writer.writeheader()
        writer.writerows(matches)


# ---------------------------------------------------------------------------
# TF expression lookup
# ---------------------------------------------------------------------------

def lookup_tf_expression(tf_names, cell_types_keys):
    """
    Look up expression of TF genes across cell types in the GEX h5ad.

    Returns dict: {tf_name: {cell_type: mean_expression}}.
    """
    if not tf_names:
        return {}
    path = cfg.GEX_H5AD
    if not os.path.exists(path):
        print(f"  WARNING: GEX h5ad not found: {path}")
        return {}

    try:
        import scanpy as sc
        adata = sc.read_h5ad(path, backed="r")
    except Exception as e:
        print(f"  WARNING: cannot read h5ad: {e}")
        return {}

    # Map TF names to gene indices
    gene_names = list(adata.var["gene_name"].values) if "gene_name" in adata.var.columns else list(adata.var_names)
    gene_to_idx = {g: i for i, g in enumerate(gene_names)}

    valid_tfs = [tf for tf in tf_names if tf in gene_to_idx]
    if not valid_tfs:
        return {}

    result = {}
    for ct_key in set(k for k, _ in cell_types_keys):
        if ct_key not in adata.obs.columns:
            continue
        for ct_name in set(c for k, c in cell_types_keys if k == ct_key):
            ct_mask = (adata.obs[ct_key] == ct_name).values
            if ct_mask.sum() == 0:
                continue
            for tf in valid_tfs:
                idx = gene_to_idx[tf]
                vals = adata.X[ct_mask, idx]
                if hasattr(vals, 'toarray'):
                    vals = vals.toarray().flatten()
                else:
                    vals = np.asarray(vals).flatten()
                mean_expr = float(np.mean(vals))
                result.setdefault(tf, {})[f"{ct_key}/{ct_name}"] = mean_expr

    return result


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description="025 — Motif matching with TOMTOM")
    parser.add_argument("--csv", default=None)
    parser.add_argument("--motif-db", default=cfg.MOTIF_DB_MEME)
    parser.add_argument("--pvalue", type=float, default=cfg.TOMTOM_EVALUE,
                        help="E-value threshold for top matches (default: $TOMTOM_EVALUE)")
    parser.add_argument("--full-thresh", type=float,
                        default=float(os.environ.get("TOMTOM_FULL_THRESH", "100")),
                        help="E-value threshold for full rank output (default: $TOMTOM_FULL_THRESH or 100)")
    parser.add_argument("--exclude-prefixes",
                        default=os.environ.get("TOMTOM_EXCLUDE_PREFIXES", ""),
                        help="Comma-separated prefixes to exclude (default: $TOMTOM_EXCLUDE_PREFIXES)")
    parser.add_argument("--window", type=int, default=cfg.MOTIF_WINDOW)
    parser.add_argument("--n-rank-labels", type=int, default=5,
                        help="Number of top hits to label in rank plot (default: 5)")
    args = parser.parse_args()

    # Parse exclude prefixes
    exclude_prefixes = [p.strip() for p in args.exclude_prefixes.split(",") if p.strip()]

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
    print(f"  {len(rows)} variant×cell-type rows")
    print(f"  Motif DB: {args.motif_db}")
    print(f"  Top-match E-value thresh: {args.pvalue}")
    print(f"  Full-output E-value thresh: {args.full_thresh}")
    if exclude_prefixes:
        print(f"  Exclude prefixes: {', '.join(exclude_prefixes)}")
    else:
        print(f"  Exclude prefixes: (none)")

    if not os.path.exists(args.motif_db):
        print(f"ERROR: Motif database not found: {args.motif_db}", file=sys.stderr)
        sys.exit(1)

    # Parse motif database once for logo comparison plots and name lookup
    print(f"  Parsing motif database...")
    t0 = time.time()
    db_motifs = parse_meme_db(args.motif_db)
    id_to_name = parse_meme_names(args.motif_db)
    print(f"  {len(db_motifs)} motifs loaded, "
          f"{len(id_to_name)} names parsed ({time.time()-t0:.1f}s)")

    ct_groups = defaultdict(list)
    for row in rows:
        ct_groups[(row["level"], row["group"])].append(row)

    # Count total unique variants for progress
    all_jobs = []
    for (key, cell_type), ct_rows in ct_groups.items():
        seen = set()
        for row in ct_rows:
            vkey = (row["chrom"], row["pos"], row["ref"], row["alt"])
            if vkey not in seen:
                seen.add(vkey)
                all_jobs.append((key, cell_type, row))
    print(f"  {len(all_jobs)} unique variant×cell-type jobs across {len(ct_groups)} cell types")

    all_summaries = []
    all_ct_keys = set()
    # Collect (variant_dir, tomtom_dir) for TF expression pass later
    processed_variants = []
    t_start = time.time()
    job_num = 0

    n_ct = len(ct_groups)
    for ct_idx, ((key, cell_type), ct_rows) in enumerate(ct_groups.items(), 1):
        ct = cfg.CellType(cell_type, key)
        all_ct_keys.add((key, cell_type))

        seen = set()
        unique_rows = []
        for row in ct_rows:
            vkey = (row["chrom"], row["pos"], row["ref"], row["alt"])
            if vkey not in seen:
                seen.add(vkey)
                unique_rows.append(row)

        print(f"\n[{ct_idx}/{n_ct}] {cell_type} — {len(unique_rows)} variants")

        for row in unique_rows:
            job_num += 1

            v = cfg.Variant(row["chrom"], row["pos"], row["ref"], row["alt"])
            vdir = ct.variant_dir(v)

            # Load attribution
            shap_ref_path = os.path.join(vdir, "shap_ref_projected.npy")
            shap_alt_path = os.path.join(vdir, "shap_alt_projected.npy")
            ohe_ref_path = os.path.join(vdir, "ohe_ref.npy")

            if not os.path.exists(shap_ref_path):
                print(f"  [{job_num}/{len(all_jobs)}] SKIP {v.display}: no attribution")
                continue

            t0 = time.time()
            shap_ref = np.load(shap_ref_path)
            shap_alt = np.load(shap_alt_path)
            ohe_ref = np.load(ohe_ref_path)
            ohe_alt = np.load(os.path.join(vdir, "ohe_alt.npy"))

            # Load metadata for var_idx
            meta_path = os.path.join(vdir, "metadata.json")
            with open(meta_path) as f:
                meta = json.load(f)
            var_idx = meta.get("var_idx_in_seq", cfg.INPUT_LEN // 2)

            # Extract motif
            pwm, pwm_start, pwm_end = extract_motif_pwm(
                shap_ref, shap_alt, ohe_ref, ohe_alt, var_idx, window=args.window)

            # Write query MEME
            motif_name = f"{v.label}_{cell_type}"
            query_path = os.path.join(vdir, "motif_query.meme")
            write_meme_file(pwm, motif_name, query_path)
            motif_width = pwm.shape[0]

            # SNP position within the query motif (for overlap filtering)
            snp_idx_in_query = var_idx - pwm_start

            # ── Run TOMTOM ──
            # All TOMTOM outputs go in tomtom_results/
            tomtom_dir = os.path.join(vdir, "tomtom_results")
            all_matches = run_tomtom(query_path, args.motif_db, tomtom_dir,
                                     pvalue_thresh=args.full_thresh)
            # Note: run_tomtom now renames tomtom.tsv → tomtom_raw.tsv

            # ── Filter ──
            all_matches = filter_matches(all_matches,
                                         exclude_prefixes=exclude_prefixes,
                                         snp_idx_in_query=snp_idx_in_query)

            # Save filtered results
            _write_matches_tsv(all_matches,
                               os.path.join(tomtom_dir, "tomtom_filtered.tsv"))

            # Strict-threshold top hits
            matches = filter_matches(all_matches, evalue_thresh=args.pvalue)
            _write_matches_tsv(matches,
                               os.path.join(tomtom_dir, "tomtom_tophits.tsv"))

            n_matches = len(matches)
            n_full = len(all_matches)
            top_match = matches[0]["target_name"] if matches else "none"
            elapsed_v = time.time() - t0
            print(f"  [{job_num}/{len(all_jobs)}] {v.display} → "
                  f"{n_matches} sig match(es) ({n_full} total), top: {top_match}, "
                  f"motif: {motif_width}bp ({elapsed_v:.1f}s)")

            # ── Rank scatter plot ──
            if all_matches:
                for ext in ("png", "pdf"):
                    try:
                        plot_rank_scatter(
                            all_matches, id_to_name,
                            out_path=os.path.join(tomtom_dir,
                                                  f"tomtom_rank_plot.{ext}"),
                            n_labels=args.n_rank_labels,
                            title="Disrupted motif identity",
                        )
                    except Exception as e:
                        print(f"    Rank plot (.{ext}) failed: {e}")
                print(f"    Wrote rank plot (PNG + PDF)")

            # ── Query motif logo (same for all matches) ──
            for ext in ("png", "pdf"):
                try:
                    plot_query_logo(
                        pwm, os.path.join(tomtom_dir, f"query.{ext}"))
                except Exception as e:
                    print(f"    Query logo (.{ext}) failed: {e}")

            # ── Match logos (top 3 matches) ──
            n_logo_plots = 0
            for mi, m in enumerate(matches[:3]):
                target_id = m["target_id"]
                if target_id in db_motifs:
                    human_name = id_to_name.get(target_id, target_id)
                    for ext in ("png", "pdf"):
                        out = os.path.join(tomtom_dir,
                                           f"match_{mi+1}.{ext}")
                        try:
                            plot_match_logo(
                                db_motifs[target_id], target_id,
                                human_name, m["offset"],
                                m["orientation"], m["p_value"], out)
                        except Exception as e:
                            print(f"    Match logo {mi+1} (.{ext}) failed: {e}")
                    n_logo_plots += 1
            if n_logo_plots:
                print(f"    Wrote query + {n_logo_plots} match logo(s) (PNG + PDF)")

            processed_variants.append((key, cell_type, v, vdir, tomtom_dir))

            # ── Build enriched summary row ──
            pred_log2fc = meta.get("log2fc_mean", "")
            if isinstance(pred_log2fc, (int, float)):
                pred_log2fc = f"{pred_log2fc:.4f}"
            obs_alt_frac = row.get("pooled_alt_frac", "")

            all_summaries.append({
                "snp_id_full": row["snp_id_full"],
                "level": key, "group": cell_type,
                "pred_log2fc": pred_log2fc,
                "observed_alt_frac": obs_alt_frac,
                "motif_width": motif_width,
                "n_matches": n_matches,
                "top_match": top_match,
                "top_pvalue": f"{matches[0]['p_value']:.2e}" if matches else "",
                "top_evalue": f"{matches[0]['e_value']:.2e}" if matches else "",
                "top_offset": matches[0]["offset"] if matches else "",
                "top_orientation": matches[0]["orientation"] if matches else "",
                "top_tf_expr": "",  # filled in after expression lookup
            })

    # ── TF expression lookup (one h5ad read for all matched TFs) ──
    print(f"\nCollecting matched TF names...")
    all_tf_names = set()
    variant_tfs = {}  # vdir → [tf_name, ...]
    for key, cell_type, v, vdir, tomtom_dir in processed_variants:
        tophits_path = os.path.join(tomtom_dir, "tomtom_tophits.tsv")
        if not os.path.exists(tophits_path):
            continue
        with open(tophits_path) as f:
            reader = csv.DictReader(f, delimiter="\t")
            tfs = [r["target_name"] for r in reader if r.get("target_name")]
        if tfs:
            variant_tfs[vdir] = tfs
            all_tf_names.update(tfs)

    if all_tf_names:
        print(f"  {len(all_tf_names)} unique TF(s) to look up across "
              f"{len(variant_tfs)} variants")
        t0 = time.time()
        tf_expr = lookup_tf_expression(list(all_tf_names), list(all_ct_keys))
        print(f"  Expression lookup: {time.time()-t0:.1f}s")

        n_written = 0
        for vdir, tfs in variant_tfs.items():
            expr_path = os.path.join(vdir, "tf_expression.tsv")
            with open(expr_path, "w") as f:
                f.write("tf_name\tcell_type\tmean_expression\n")
                for tf in tfs:
                    if tf in tf_expr:
                        for ct_label, expr_val in sorted(tf_expr[tf].items()):
                            f.write(f"{tf}\t{ct_label}\t{expr_val:.6f}\n")
            n_written += 1
        print(f"  Wrote TF expression for {n_written} variants")

        # Backfill top_tf_expr into summary rows
        for s in all_summaries:
            top_tf = s.get("top_match", "")
            if top_tf and top_tf != "none" and top_tf in tf_expr:
                ct_label = f"{s['level']}/{s['group']}"
                expr_val = tf_expr[top_tf].get(ct_label)
                if expr_val is not None:
                    s["top_tf_expr"] = f"{expr_val:.4f}"
    else:
        print(f"  No TF matches found — skipping expression lookup")

    # Batch summary
    if all_summaries:
        batch_dir = cfg.make_batch_dir("025_motif")
        summary_path = os.path.join(batch_dir, "summary.csv")
        with open(summary_path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=all_summaries[0].keys())
            writer.writeheader()
            writer.writerows(all_summaries)
        print(f"\nBatch summary: {summary_path}")

    elapsed = time.time() - t_start
    print(f"\nDone. {len(all_summaries)} variants processed in "
          f"{elapsed:.0f}s ({elapsed/60:.1f} min)")


if __name__ == "__main__":
    main()
