#!/usr/bin/env python3
"""
020_attribution.py — Integrated-gradients attribution for REF and ALT
======================================================================

Computes per-base attribution scores for both allele sequences.
Reads ohe_ref.npy / ohe_alt.npy from step 010 output.

Usage:
    source config.sh
    python 020_attribution.py              # uses latest 010 batch
    python 020_attribution.py --csv ...

Outputs (in each variant directory):
    shap_ref.npy, shap_alt.npy               raw IG (L, 4)
    shap_ref_projected.npy, shap_alt_projected.npy   IG × OHE (L, 4)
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
# Attribution: integrated gradients (batched for GPU efficiency)
# ---------------------------------------------------------------------------

def dinuc_shuffle(ohe, n=20, rng=None):
    """Generate dinucleotide-shuffled baselines."""
    if rng is None:
        rng = np.random.default_rng(42)
    seq_str = "".join(cfg.IDX_TO_BASE[i] for i in np.argmax(ohe, axis=1))
    shuffled = []
    for _ in range(n):
        s = list(seq_str)
        for i in range(len(s) - 1, 0, -1):
            j = rng.integers(0, i + 1)
            s[i], s[j] = s[j], s[i]
        shuffled.append(cfg.one_hot_encode("".join(s)))
    return np.array(shuffled)


def integrated_gradients(model, ohe, baselines, n_steps=50, chunk_size=5):
    """Batched integrated gradients over multiple baselines."""
    import tensorflow as tf

    L = ohe.shape[0]
    alphas = np.linspace(0, 1, n_steps + 1).astype(np.float32)
    ig_accum = np.zeros((L, 4), dtype=np.float64)

    for ci in range(0, len(baselines), chunk_size):
        chunk = baselines[ci:ci + chunk_size]
        n_chunk = len(chunk)
        all_interps = np.empty((n_chunk * (n_steps + 1), L, 4), dtype=np.float32)
        diffs = np.empty((n_chunk, L, 4), dtype=np.float32)

        for i, bg in enumerate(chunk):
            diff = ohe - bg
            diffs[i] = diff
            for j, alpha in enumerate(alphas):
                all_interps[i * (n_steps + 1) + j] = bg + alpha * diff

        interps_t = tf.constant(all_interps)
        with tf.GradientTape() as tape:
            tape.watch(interps_t)
            preds = model(interps_t, training=False)
            total = tf.reduce_sum(preds[1])
        grads = tape.gradient(total, interps_t).numpy()
        del interps_t
        tf.keras.backend.clear_session()

        grads = grads.reshape(n_chunk, n_steps + 1, L, 4)
        avg_grads = grads.mean(axis=1)
        igs = avg_grads * diffs
        ig_accum += igs.sum(axis=0)

    return ig_accum / len(baselines)


def compute_attribution(model, ohe_fwd, n_shuffles=20):
    """IG averaged over shuffled baselines, fwd + RC."""
    rng = np.random.default_rng(42)
    baselines = dinuc_shuffle(ohe_fwd, n=n_shuffles, rng=rng)

    ig_fwd = integrated_gradients(model, ohe_fwd, baselines)
    ohe_rc = cfg.reverse_complement_ohe(ohe_fwd)
    baselines_rc = baselines[:, ::-1, ::-1].copy()
    ig_rc = integrated_gradients(model, ohe_rc, baselines_rc)
    ig_rc_fwd = ig_rc[::-1, ::-1]

    return 0.5 * (ig_fwd + ig_rc_fwd)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description="020 — Attribution scores (integrated gradients)")
    parser.add_argument("--csv", default=None)
    parser.add_argument("--n-shuffles", type=int,
                        default=int(os.environ.get("N_SHUFFLES", "20")))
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
    print(f"  {len(rows)} variant×cell-type rows")
    print(f"  n_shuffles: {args.n_shuffles}")

    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "2"

    # Group by cell type
    ct_groups = defaultdict(list)
    for row in rows:
        ct_groups[(row["level"], row["group"])].append(row)

    all_summaries = []
    t_start = time.time()

    for (key, cell_type), ct_rows in ct_groups.items():
        ct = cfg.CellType(cell_type, key)
        print(f"\n{'='*60}\n{ct.display}\n{'='*60}")
        if not ct.validate():
            continue

        folds = ct.available_folds()
        if not folds:
            print("  SKIP: no models")
            continue

        # Deduplicate variants
        seen = set()
        unique_jobs = []
        for row in ct_rows:
            vkey = (row["chrom"], row["pos"], row["ref"], row["alt"])
            if vkey in seen:
                continue
            seen.add(vkey)
            unique_jobs.append(row)

        import tensorflow as tf

        for row in unique_jobs:
            v = cfg.Variant(row["chrom"], row["pos"], row["ref"], row["alt"])
            vdir = ct.variant_dir(v)

            ohe_ref_path = os.path.join(vdir, "ohe_ref.npy")
            ohe_alt_path = os.path.join(vdir, "ohe_alt.npy")
            if not os.path.exists(ohe_ref_path):
                print(f"  SKIP {v.display}: ohe_ref.npy not found (run 010 first)")
                continue

            ohe_ref = np.load(ohe_ref_path)
            ohe_alt = np.load(ohe_alt_path)

            print(f"  {v.display} ...", end="", flush=True)
            t0 = time.time()

            # Average attribution across folds
            ig_ref_accum = np.zeros_like(ohe_ref, dtype=np.float64)
            ig_alt_accum = np.zeros_like(ohe_alt, dtype=np.float64)
            n_folds_used = 0

            for fold in folds:
                mp = ct.model_path(fold)
                if not os.path.exists(mp):
                    continue
                model = tf.keras.models.load_model(mp, compile=False)
                ig_ref_accum += compute_attribution(model, ohe_ref, args.n_shuffles)
                ig_alt_accum += compute_attribution(model, ohe_alt, args.n_shuffles)
                n_folds_used += 1
                del model
                tf.keras.backend.clear_session()

            if n_folds_used == 0:
                continue

            ig_ref = ig_ref_accum / n_folds_used
            ig_alt = ig_alt_accum / n_folds_used

            # Save raw and projected
            np.save(os.path.join(vdir, "shap_ref.npy"), ig_ref.astype(np.float32))
            np.save(os.path.join(vdir, "shap_alt.npy"), ig_alt.astype(np.float32))
            np.save(os.path.join(vdir, "shap_ref_projected.npy"),
                    (ig_ref * ohe_ref).astype(np.float32))
            np.save(os.path.join(vdir, "shap_alt_projected.npy"),
                    (ig_alt * ohe_alt).astype(np.float32))

            elapsed = time.time() - t0
            print(f" {n_folds_used} folds, {elapsed:.0f}s")

            all_summaries.append({
                "snp_id_full": row["snp_id_full"],
                "level": key, "group": cell_type,
                "n_folds": n_folds_used,
                "time_s": f"{elapsed:.1f}",
                "status": "OK",
            })

    if all_summaries:
        batch_dir = cfg.make_batch_dir("020_attribution")
        summary_path = os.path.join(batch_dir, "summary.csv")
        with open(summary_path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=all_summaries[0].keys())
            writer.writeheader()
            writer.writerows(all_summaries)
        print(f"\nBatch summary: {summary_path}")

    print(f"\nDone in {time.time()-t_start:.0f}s")


if __name__ == "__main__":
    main()
