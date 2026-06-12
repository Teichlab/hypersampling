#!/usr/bin/env python3
"""
010_score_variants.py — Score REF/ALT alleles with ChromBPNet
==============================================================

For each SNP × cell type, predicts profiles and log-counts using the
fold-ensemble ChromBPNet model.  All SNPs proceed — no filtering.

Usage:
    source config.sh
    python 010_score_variants.py                   # default CSV
    python 010_score_variants.py --csv snps.csv    # explicit CSV

Outputs:
    Per variant: results/<key>/<ct>/variants/<label>/
        ref_profile.npy, alt_profile.npy, ohe_ref.npy, ohe_alt.npy, metadata.json
    Batch:       results/010_score/batch/<timestamp>/summary.csv
"""

import argparse
import csv
import json
import os
import sys
import time
from collections import defaultdict
from datetime import datetime

import numpy as np

import pipeline_config as cfg


# ---------------------------------------------------------------------------
# Model prediction
# ---------------------------------------------------------------------------

def predict_allele(model, ohe):
    """Predict profile and log-counts for one allele (fwd + RC averaged)."""
    ohe_rc = cfg.reverse_complement_ohe(ohe)
    preds_fwd = model.predict(ohe[np.newaxis, ...], verbose=0)
    preds_rc = model.predict(ohe_rc[np.newaxis, ...], verbose=0)

    def to_prob(prof):
        if prof.ndim == 2:
            prof = prof.sum(axis=-1)
        p = np.exp(prof - prof.max())
        return p / p.sum()

    prob_fwd = to_prob(preds_fwd[0][0])
    prob_rc = to_prob(preds_rc[0][0])[::-1]
    profile = 0.5 * (prob_fwd + prob_rc)
    profile = profile / profile.sum()
    log_counts = 0.5 * (float(preds_fwd[1][0]) + float(preds_rc[1][0]))
    return profile, log_counts


def score_variant(model, ohe_ref, ohe_alt):
    """Score one variant with one model fold."""
    prof_ref, logc_ref = predict_allele(model, ohe_ref)
    prof_alt, logc_alt = predict_allele(model, ohe_alt)
    counts_ref = np.exp(logc_ref)
    counts_alt = np.exp(logc_alt)
    log2fc = np.log2(counts_alt / counts_ref) if counts_ref > 0 else np.nan
    return {
        "log2fc": log2fc,
        "jsd": cfg.jsd(prof_ref, prof_alt),
        "counts_ref": counts_ref, "counts_alt": counts_alt,
        "logcounts_ref": logc_ref, "logcounts_alt": logc_alt,
        "profile_ref": prof_ref, "profile_alt": prof_alt,
    }


def prepare_seqs(chrom, pos, ref, alt, fasta):
    """Extract reference-centred sequences and return OHE + metadata."""
    half = cfg.INPUT_LEN // 2
    seq_start = pos - half
    seq_end = pos + half + (cfg.INPUT_LEN % 2)
    var_idx = pos - seq_start
    seq = fasta.fetch(chrom, seq_start, seq_end).upper()
    if len(seq) != cfg.INPUT_LEN:
        raise ValueError(f"Got {len(seq)} bp, expected {cfg.INPUT_LEN}")
    genome_base = seq[var_idx]
    ref_match = genome_base == ref
    seq_ref = seq[:var_idx] + ref + seq[var_idx + 1:]
    seq_alt = seq[:var_idx] + alt + seq[var_idx + 1:]
    return cfg.one_hot_encode(seq_ref), cfg.one_hot_encode(seq_alt), seq_start, ref_match


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description="010 — Score variant effects with ChromBPNet")
    parser.add_argument("--csv", default=None, help="Input CSV (default: $INPUT_CSV)")
    parser.add_argument("--folds", type=int, nargs="*", default=None)
    parser.add_argument("--min-log2fc", type=float, default=0.2)
    args = parser.parse_args()

    csv_path = args.csv or os.environ.get("INPUT_CSV",
                os.path.join(cfg.SCRIPT_DIR, "data", "snps", "snps.csv"))
    print(f"Loading: {csv_path}")
    rows = cfg.load_input_csv(csv_path)
    print(f"  {len(rows)} variant×cell-type rows")

    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "2"

    import pysam
    fasta = pysam.FastaFile(cfg.REF_FASTA)

    # ── Validate coordinates against reference genome ──
    # This catches 0-based/1-based confusion before wasting GPU time.
    unique_variants = {}
    for row in rows:
        vkey = (row["chrom"], row["pos"], row["ref"], row["alt"])
        if vkey not in unique_variants:
            unique_variants[vkey] = row["snp_id_full"]

    print(f"\n  Validating {len(unique_variants)} unique variant(s) against {cfg.REF_FASTA}...")
    n_ok = 0
    n_mismatch = 0
    for (chrom, pos, ref, alt), snp_id in unique_variants.items():
        matches, actual = cfg.validate_ref_allele(fasta, chrom, pos, ref)
        if matches:
            n_ok += 1
        else:
            n_mismatch += 1
            print(f"    REF MISMATCH: {snp_id} → 0-based pos {pos}: "
                  f"expected {ref}, genome has {actual}", file=sys.stderr)

    print(f"  REF validation: {n_ok} OK, {n_mismatch} mismatch")
    if n_mismatch > 0 and n_ok == 0:
        print("  FATAL: All variants have REF mismatches. "
              "Check coordinate convention (1-based vs 0-based).", file=sys.stderr)
        sys.exit(1)
    if n_mismatch > 0:
        print(f"  WARNING: {n_mismatch} variant(s) have REF mismatches — "
              f"these will still be scored but results may be unreliable.",
              file=sys.stderr)

    # Group by cell type so each model is loaded once
    ct_groups = defaultdict(list)
    for row in rows:
        ct_groups[(row["level"], row["group"])].append(row)

    all_summaries = []
    t_start = time.time()
    n_done = 0

    for (key, cell_type), ct_rows in ct_groups.items():
        ct = cfg.CellType(cell_type, key)
        print(f"\n{'='*60}\n{ct.display}  ({len(ct_rows)} variants)\n{'='*60}")
        if not ct.validate():
            print(f"  SKIPPING (validation failed)")
            continue

        peaks = cfg.load_peaks(ct.peaks_file)
        folds = args.folds or ct.available_folds()
        if not folds:
            print(f"  SKIPPING (no models)")
            continue

        # Prepare all variants for this cell type
        variant_data = []
        for row in ct_rows:
            try:
                ohe_ref, ohe_alt, seq_start, ref_match = prepare_seqs(
                    row["chrom"], row["pos"], row["ref"], row["alt"], fasta)
                peak_info = cfg.check_peak_overlap(peaks, row["chrom"], row["pos"])
                variant_data.append({
                    "row": row, "ohe_ref": ohe_ref, "ohe_alt": ohe_alt,
                    "seq_start": seq_start, "ref_match": ref_match,
                    "peak_info": peak_info, "fold_results": [],
                    "profiles_ref": [], "profiles_alt": [],
                })
            except Exception as e:
                print(f"  SKIP {row['snp_id_full']}: {e}", file=sys.stderr)

        if not variant_data:
            continue

        # Score across folds
        import tensorflow as tf
        for fold in folds:
            mp = ct.model_path(fold)
            if not os.path.exists(mp):
                continue
            print(f"  fold_{fold}: {len(variant_data)} variants...", end="", flush=True)
            t0 = time.time()
            model = tf.keras.models.load_model(mp, compile=False)
            for vd in variant_data:
                scores = score_variant(model, vd["ohe_ref"], vd["ohe_alt"])
                scores["fold"] = fold
                vd["fold_results"].append(scores)
                vd["profiles_ref"].append(scores["profile_ref"])
                vd["profiles_alt"].append(scores["profile_alt"])
            del model
            tf.keras.backend.clear_session()
            print(f" {time.time()-t0:.0f}s")

        # Aggregate and save
        for vd in variant_data:
            row = vd["row"]
            fr = vd["fold_results"]
            n = len(fr)
            if n == 0:
                continue

            log2fc_mean = float(np.mean([r["log2fc"] for r in fr]))
            log2fc_std = float(np.std([r["log2fc"] for r in fr]))
            avg_prof_ref = np.mean(vd["profiles_ref"], axis=0)
            avg_prof_alt = np.mean(vd["profiles_alt"], axis=0)
            pi = vd["peak_info"]

            # Concordance with ASA
            asa_af = None
            concordant = None
            try:
                asa_af = float(row.get("pooled_alt_frac", ""))
                asa_dir = "alt_up" if asa_af > 0.5 else "ref_up"
                cbp_dir = "alt_up" if log2fc_mean > 0 else "ref_up"
                concordant = asa_dir == cbp_dir
            except (ValueError, TypeError):
                pass

            v = cfg.Variant(row["chrom"], row["pos"], row["ref"], row["alt"])
            outdir = ct.variant_dir(v)
            np.save(os.path.join(outdir, "ref_profile.npy"), avg_prof_ref)
            np.save(os.path.join(outdir, "alt_profile.npy"), avg_prof_alt)
            np.save(os.path.join(outdir, "ohe_ref.npy"), vd["ohe_ref"])
            np.save(os.path.join(outdir, "ohe_alt.npy"), vd["ohe_alt"])

            meta = {
                "variant": v.label, "chrom": v.chrom, "pos": v.pos,
                "ref": v.ref, "alt": v.alt,
                "seq_start": vd["seq_start"],
                "seq_end": vd["seq_start"] + cfg.INPUT_LEN,
                "input_len": cfg.INPUT_LEN,
                "var_idx_in_seq": v.pos - vd["seq_start"],
                "log2fc_mean": log2fc_mean, "log2fc_std": log2fc_std,
                "n_folds": n, "ref_match": vd["ref_match"],
                "in_peak": pi["in_peak"],
                "peak_start": pi["peak_start"], "peak_end": pi["peak_end"],
                "asa_alt_frac": asa_af, "concordant": concordant,
                "counts_ref_mean": float(np.mean([r["counts_ref"] for r in fr])),
                "counts_alt_mean": float(np.mean([r["counts_alt"] for r in fr])),
            }
            with open(os.path.join(outdir, "metadata.json"), "w") as f:
                json.dump(meta, f, indent=2)

            summary = {
                # Original input columns (carried through for downstream use)
                "snp_id_full": row["snp_id_full"],
                "level": key, "group": cell_type,
                "pooled_alt_frac": row.get("pooled_alt_frac", ""),
                "observed_log2fc": row.get("log2fc", ""),
                # Predicted values from ChromBPNet
                "pred_log2fc_mean": f"{log2fc_mean:.6f}",
                "pred_log2fc_std": f"{log2fc_std:.6f}",
                "counts_ref_mean": f"{meta['counts_ref_mean']:.4f}",
                "counts_alt_mean": f"{meta['counts_alt_mean']:.4f}",
                "in_peak": str(pi["in_peak"]),
                "ref_match": str(vd["ref_match"]),
                "concordant": str(concordant) if concordant is not None else "",
            }
            all_summaries.append(summary)
            n_done += 1
            print(f"    {v.display:40s} log2FC={log2fc_mean:+.4f}")

    # Write batch summary
    if all_summaries:
        batch_dir = cfg.make_batch_dir("010_score")
        summary_path = os.path.join(batch_dir, "summary.csv")
        import shutil
        shutil.copy2(csv_path, os.path.join(batch_dir, "input.csv"))
        with open(summary_path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=all_summaries[0].keys())
            writer.writeheader()
            writer.writerows(all_summaries)
        print(f"\nSummary: {summary_path}")

    elapsed = time.time() - t_start
    print(f"Done. {n_done} scored in {elapsed:.0f}s")


if __name__ == "__main__":
    main()
