#!/usr/bin/env python3
"""
015_score_region.py — Score common gnomAD variants in a large window + LD
==========================================================================

For each index SNP, queries gnomAD for common variants (MAF ≥ threshold)
in a configurable window, scores each with ChromBPNet, and computes LD (r²)
with the index SNP using 1000 Genomes Phase 3 data.

Predictions are BATCHED for GPU efficiency: all variants in a window are
stacked into a single tensor and predicted in one model call per fold.

Usage:
    source config.sh
    python 015_score_region.py
    python 015_score_region.py --csv ... --window 50000 --maf 0.01

Outputs:
    Per variant: results/<key>/<ct>/variants/<label>/region_variants.tsv
    Batch:       results/015_region/batch/<timestamp>/summary.csv
"""

import argparse
import csv
import json
import os
import subprocess
import sys
import time
from collections import defaultdict

import numpy as np

import pipeline_config as cfg

# Force unbuffered stdout so SLURM logs appear in real time
sys.stdout.reconfigure(line_buffering=True)
sys.stderr.reconfigure(line_buffering=True)


# ---------------------------------------------------------------------------
# LD computation from 1000 Genomes
# ---------------------------------------------------------------------------

def compute_ld_1kg(chrom, index_pos_1, index_ref, index_alt,
                   variant_list, population="EUR"):
    """
    Compute r² between the index SNP and each variant using 1000G Phase 3.
    Returns dict {(pos_1based, alt): r2_value}.

    Prints diagnostic messages to stderr on failure so problems are visible.
    """
    kg_dir = cfg.KG_VCF_DIR
    if not kg_dir or not os.path.isdir(kg_dir):
        print(f"    LD FAIL: KG_VCF_DIR not set or missing: {kg_dir!r}",
              file=sys.stderr)
        return {}

    vcf_path = None
    tried = []
    bare = chrom.replace("chr", "")
    for pat in [
        # 1KG GRCh38 30x high-coverage (2022, preferred)
        f"1kGP_high_coverage_Illumina.{chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz",
        # chrX has a .v2 suffix in the 2022 release
        f"1kGP_high_coverage_Illumina.{chrom}.filtered.SNV_INDEL_SV_phased_panel.v2.vcf.gz",
        # 1KG GRCh38 NYGC naming variant
        f"CCDG_14151_B01_GRM_WGS_2020-08-05_{chrom}.filtered.shapeit2-duohmm-phased.vcf.gz",
        # 1KG Phase 3 GRCh37 (legacy — will need chr-prefix stripping)
        f"ALL.{chrom}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
        f"ALL.chr{bare}.phase3_shapeit2_mvncall_integrated_v5b.20130502.genotypes.vcf.gz",
        f"ALL.{chrom}.phase3_shapeit2_mvncall_integrated_v5a.20130502.genotypes.vcf.gz",
        f"{chrom}.vcf.gz",
    ]:
        candidate = os.path.join(kg_dir, pat)
        tried.append(candidate)
        if os.path.exists(candidate):
            vcf_path = candidate
            break
    if vcf_path is None:
        print(f"    LD FAIL: No 1KG VCF found for {chrom}. Tried:\n"
              + "\n".join(f"      {p}" for p in tried), file=sys.stderr)
        return {}

    all_positions = {index_pos_1}
    for v in variant_list:
        all_positions.add(v["pos_1based"])
    if len(all_positions) < 2:
        print(f"    LD FAIL: Only 1 unique position (need ≥ 2)", file=sys.stderr)
        return {}

    min_pos = min(all_positions)
    max_pos = max(all_positions)

    # ── Detect contig naming convention in the VCF ──
    # 1KG Phase 3 uses bare chromosome names (1, 2, ...) despite "chr" in
    # the filename.  Query with whichever convention the VCF actually uses.
    query_chrom = chrom
    try:
        hdr = subprocess.run(
            ["tabix", "-l", vcf_path],
            capture_output=True, text=True, timeout=15)
        vcf_contigs = set(hdr.stdout.strip().split("\n"))
        bare = chrom.replace("chr", "")
        if chrom not in vcf_contigs and bare in vcf_contigs:
            query_chrom = bare
        elif chrom not in vcf_contigs and bare not in vcf_contigs:
            print(f"    LD FAIL: Neither '{chrom}' nor '{bare}' found in VCF "
                  f"contigs: {sorted(vcf_contigs)[:5]}...", file=sys.stderr)
            return {}
    except Exception:
        pass  # fall through and try the query anyway

    region = f"{query_chrom}:{min_pos}-{max_pos}"

    try:
        result = subprocess.run(
            ["tabix", vcf_path, region],
            capture_output=True, text=True, timeout=120)
        if result.returncode != 0:
            print(f"    LD FAIL: tabix returned exit code {result.returncode}\n"
                  f"      cmd: tabix {vcf_path} {region}\n"
                  f"      stderr: {result.stderr.strip()[:300]}", file=sys.stderr)
            return {}
    except FileNotFoundError:
        print(f"    LD FAIL: 'tabix' not found on PATH", file=sys.stderr)
        return {}
    except subprocess.TimeoutExpired:
        print(f"    LD FAIL: tabix timed out (120s) for {region}", file=sys.stderr)
        return {}
    except Exception as e:
        print(f"    LD FAIL: tabix exception: {e}", file=sys.stderr)
        return {}

    n_vcf_lines = sum(1 for line in result.stdout.strip().split("\n") if line)
    if n_vcf_lines == 0:
        print(f"    LD FAIL: tabix returned 0 VCF lines for {region}\n"
              f"      VCF: {vcf_path}", file=sys.stderr)
        return {}

    # Get sample IDs from header
    sample_ids = None
    try:
        header_result = subprocess.run(
            ["tabix", "-H", vcf_path],
            capture_output=True, text=True, timeout=30)
        for line in header_result.stdout.split("\n"):
            if line.startswith("#CHROM"):
                fields = line.strip().split("\t")
                sample_ids = fields[9:]
                break
    except Exception as e:
        print(f"    LD FAIL: tabix -H exception: {e}", file=sys.stderr)
        return {}
    if not sample_ids:
        print(f"    LD FAIL: Could not parse sample IDs from VCF header",
              file=sys.stderr)
        return {}

    n_samples = len(sample_ids)
    genotype_data = {}

    for line in result.stdout.strip().split("\n"):
        if not line:
            continue
        fields = line.split("\t")
        if len(fields) < 10:
            continue
        pos = int(fields[1])
        if pos not in all_positions:
            continue
        vcf_ref = fields[3]
        vcf_alts = fields[4].split(",")
        fmt = fields[8].split(":")
        gt_field_idx = None
        for i, f in enumerate(fmt):
            if f == "GT":
                gt_field_idx = i
                break
        if gt_field_idx is None:
            continue

        for alt_idx, alt_allele in enumerate(vcf_alts):
            if len(vcf_ref) != 1 or len(alt_allele) != 1:
                continue
            dosages = np.zeros(n_samples, dtype=np.float32)
            for si, sample_gt in enumerate(fields[9:]):
                gt = sample_gt.split(":")[gt_field_idx] if ":" in sample_gt else sample_gt
                gt = gt.replace("|", "/")
                try:
                    alleles = gt.split("/")
                    dosages[si] = sum(1 for a in alleles if a == str(alt_idx + 1))
                except (ValueError, IndexError):
                    dosages[si] = np.nan
            genotype_data[(pos, alt_allele)] = dosages

    # ── Diagnose index SNP lookup ──
    index_key = (index_pos_1, index_alt)
    if index_key not in genotype_data:
        # Detailed diagnostic: what IS at or near the index position?
        nearby = {k: v for k, v in genotype_data.items()
                  if abs(k[0] - index_pos_1) <= 2}
        msg = (f"    LD FAIL: Index SNP not found in 1KG genotype data\n"
               f"      Looking for: {chrom}:{index_pos_1} {index_ref}>{index_alt}  "
               f"(1-based)\n"
               f"      Parsed {len(genotype_data)} SNP(s) from {n_vcf_lines} "
               f"VCF lines in {region}")
        if nearby:
            msg += f"\n      Nearby entries (within ±2bp):"
            for (p, a) in sorted(nearby.keys()):
                msg += f"\n        pos={p} alt={a}"
            msg += (f"\n      → This may be a coordinate convention issue "
                    f"(0-based vs 1-based)")
        else:
            # Check if any VCF line is at the exact position with different alleles
            at_pos = []
            for line in result.stdout.strip().split("\n"):
                if not line:
                    continue
                fields = line.split("\t")
                if len(fields) < 5:
                    continue
                if int(fields[1]) == index_pos_1:
                    at_pos.append(f"REF={fields[3]} ALT={fields[4]}")
            if at_pos:
                msg += (f"\n      VCF lines AT pos {index_pos_1} "
                        f"(allele mismatch?):")
                for desc in at_pos:
                    msg += f"\n        {desc}"
            else:
                msg += (f"\n      No VCF lines at pos {index_pos_1}."
                        f"\n      Check: is {index_pos_1} correct 1-based? "
                        f"(pipeline 0-based pos = {index_pos_1 - 1})")
        print(msg, file=sys.stderr)
        return {}

    index_dosage = genotype_data[index_key]
    valid = ~np.isnan(index_dosage)
    if valid.sum() < 10:
        print(f"    LD FAIL: Index SNP has only {valid.sum()} valid genotypes "
              f"(need ≥ 10)", file=sys.stderr)
        return {}

    r2_results = {}
    n_found = 0
    for v in variant_list:
        vkey = (v["pos_1based"], v["alt"])
        if vkey not in genotype_data:
            r2_results[vkey] = np.nan
            continue
        v_dosage = genotype_data[vkey]
        both_valid = valid & ~np.isnan(v_dosage)
        if both_valid.sum() < 10:
            r2_results[vkey] = np.nan
            continue
        idx_vals = index_dosage[both_valid]
        v_vals = v_dosage[both_valid]
        if np.std(idx_vals) == 0 or np.std(v_vals) == 0:
            r2_results[vkey] = 0.0
            n_found += 1
            continue
        r = np.corrcoef(idx_vals, v_vals)[0, 1]
        r2_results[vkey] = r * r
        n_found += 1

    print(f"    LD: {n_found}/{len(variant_list)} variants with r² values")
    return r2_results


# ---------------------------------------------------------------------------
# Batched prediction
# ---------------------------------------------------------------------------

def batch_predict_log2fc(model, ohe_ref_batch, ohe_alt_batch, batch_size=512):
    """
    Score N variants in batched GPU calls.

    ohe_ref_batch: (N, L, 4)  float32
    ohe_alt_batch: (N, L, 4)  float32

    Returns: (log2fc_array, counts_ref_array, counts_alt_array)  each shape (N,)
    """
    N = ohe_ref_batch.shape[0]

    # Stack fwd + RC for both alleles into one big batch: 4N × L × 4
    ohe_ref_rc = ohe_ref_batch[:, ::-1, ::-1].copy()
    ohe_alt_rc = ohe_alt_batch[:, ::-1, ::-1].copy()
    big_batch = np.concatenate([ohe_ref_batch, ohe_ref_rc,
                                ohe_alt_batch, ohe_alt_rc], axis=0)  # (4N, L, 4)

    # Predict in chunks to stay within GPU memory
    all_logcounts = np.empty(4 * N, dtype=np.float64)
    for start in range(0, 4 * N, batch_size):
        end = min(start + batch_size, 4 * N)
        preds = model.predict(big_batch[start:end], verbose=0, batch_size=end - start)
        all_logcounts[start:end] = preds[1].flatten()

    # Average fwd + RC
    logc_ref_fwd = all_logcounts[0:N]
    logc_ref_rc = all_logcounts[N:2*N]
    logc_alt_fwd = all_logcounts[2*N:3*N]
    logc_alt_rc = all_logcounts[3*N:4*N]

    logc_ref = 0.5 * (logc_ref_fwd + logc_ref_rc)
    logc_alt = 0.5 * (logc_alt_fwd + logc_alt_rc)

    counts_ref = np.exp(logc_ref)
    counts_alt = np.exp(logc_alt)
    with np.errstate(divide="ignore", invalid="ignore"):
        log2fc = np.log2(counts_alt / counts_ref)
    log2fc[~np.isfinite(log2fc)] = np.nan

    return log2fc, counts_ref, counts_alt


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------

def main():
    parser = argparse.ArgumentParser(description="015 — Score common variants + LD")
    parser.add_argument("--csv", default=None)
    parser.add_argument("--window", type=int,
                        default=int(os.environ.get("LEVEL1_WINDOW", "50000")))
    parser.add_argument("--maf", type=float,
                        default=float(os.environ.get("MAF_THRESHOLD", "0.01")))
    parser.add_argument("--population", default=os.environ.get("KG_POPULATION", "EUR"))
    parser.add_argument("--batch-size", type=int, default=512,
                        help="GPU prediction batch size (default 512)")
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
    print(f"  Window: {args.window:,} bp, MAF ≥ {args.maf}")
    print(f"  GPU batch size: {args.batch_size}")

    os.environ["TF_CPP_MIN_LOG_LEVEL"] = "2"

    # Group by cell type
    ct_groups = defaultdict(list)
    for row in rows:
        ct_groups[(row["level"], row["group"])].append(row)

    import pysam
    fasta = pysam.FastaFile(cfg.REF_FASTA)

    all_summaries = []
    t_start = time.time()
    total_variants_scored = 0

    n_ct = len(ct_groups)
    for ct_idx, ((key, cell_type), ct_rows) in enumerate(ct_groups.items(), 1):
        ct = cfg.CellType(cell_type, key)
        print(f"\n{'='*60}")
        print(f"[{ct_idx}/{n_ct}] {ct.display}  ({len(ct_rows)} index SNPs)")
        print(f"{'='*60}")
        if not ct.validate():
            continue

        folds = ct.available_folds()
        if not folds:
            print("  SKIP: no models")
            continue

        # Deduplicate index variants
        seen_variants = set()
        unique_rows = []
        for row in ct_rows:
            vkey = (row["chrom"], row["pos"], row["ref"], row["alt"])
            if vkey not in seen_variants:
                seen_variants.add(vkey)
                unique_rows.append(row)
        n_unique = len(unique_rows)

        import tensorflow as tf

        for snp_idx, row in enumerate(unique_rows, 1):
            chrom, pos, ref, alt = row["chrom"], row["pos"], row["ref"], row["alt"]
            v = cfg.Variant(chrom, pos, ref, alt)
            t_snp = time.time()
            print(f"\n  [{snp_idx}/{n_unique}] {v.display}")

            half = args.window // 2
            win_start = max(0, pos - half)
            win_end = pos + half

            # ── gnomAD query ──
            t0 = time.time()
            gnomad_variants = cfg.query_gnomad(chrom, win_start + 1, win_end,
                                               maf_threshold=args.maf)
            print(f"    gnomAD: {len(gnomad_variants)} common variants ({time.time()-t0:.1f}s)")
            if not gnomad_variants:
                print(f"    SKIP: no common variants in window")
                continue

            # ── LD computation ──
            t0 = time.time()
            r2_map = compute_ld_1kg(chrom, pos + 1, ref, alt,
                                    gnomad_variants, population=args.population)
            ld_available = bool(r2_map)
            if ld_available:
                n_with_ld = sum(1 for v2 in r2_map.values() if not np.isnan(v2))
                print(f"    LD: {n_with_ld}/{len(gnomad_variants)} variants with r² ({time.time()-t0:.1f}s)")
            else:
                print(f"    LD: FAILED ({time.time()-t0:.1f}s) — see diagnostics above")

            # ── Prepare sequences ──
            t0 = time.time()
            scored = []
            half_seq = cfg.INPUT_LEN // 2
            n_ref_mismatch = 0
            n_seq_fail = 0
            for gv in gnomad_variants:
                gpos = gv["pos_0based"]
                seq_start = gpos - half_seq
                seq_end = gpos + half_seq + (cfg.INPUT_LEN % 2)
                try:
                    seq = fasta.fetch(chrom, seq_start, seq_end).upper()
                    if len(seq) != cfg.INPUT_LEN:
                        n_seq_fail += 1
                        continue
                except Exception:
                    n_seq_fail += 1
                    continue

                var_idx = gpos - seq_start
                genome_base = seq[var_idx]
                if genome_base != gv["ref"]:
                    n_ref_mismatch += 1
                    continue

                seq_ref = seq[:var_idx] + gv["ref"] + seq[var_idx + 1:]
                seq_alt = seq[:var_idx] + gv["alt"] + seq[var_idx + 1:]

                r2 = r2_map.get((gv["pos_1based"], gv["alt"]), np.nan)

                scored.append({
                    "gv": gv,
                    "ohe_ref": cfg.one_hot_encode(seq_ref),
                    "ohe_alt": cfg.one_hot_encode(seq_alt),
                    "r2": r2,
                })

            n_to_score = len(scored)
            if n_ref_mismatch or n_seq_fail:
                print(f"    Prep: {n_to_score} ready, "
                      f"{n_ref_mismatch} ref-mismatch, "
                      f"{n_seq_fail} seq-fail ({time.time()-t0:.1f}s)")
            else:
                print(f"    Prep: {n_to_score} variants ready ({time.time()-t0:.1f}s)")

            if not scored:
                continue

            # ── Stack into batches for GPU ──
            ohe_ref_stack = np.array([s["ohe_ref"] for s in scored])  # (N, L, 4)
            ohe_alt_stack = np.array([s["ohe_alt"] for s in scored])  # (N, L, 4)

            # ── Score across folds (batched) ──
            fold_log2fcs = []  # list of (N,) arrays, one per fold
            for fold in folds:
                mp = ct.model_path(fold)
                if not os.path.exists(mp):
                    continue
                t0 = time.time()
                model = tf.keras.models.load_model(mp, compile=False)
                log2fc, _, _ = batch_predict_log2fc(
                    model, ohe_ref_stack, ohe_alt_stack,
                    batch_size=args.batch_size)
                fold_log2fcs.append(log2fc)
                del model
                tf.keras.backend.clear_session()
                print(f"    Fold {fold}: {n_to_score} variants scored ({time.time()-t0:.1f}s)")

            if not fold_log2fcs:
                continue

            # ── Aggregate across folds ──
            all_folds = np.stack(fold_log2fcs, axis=0)  # (n_folds, N)
            mean_log2fc = np.nanmean(all_folds, axis=0)  # (N,)
            std_log2fc = np.nanstd(all_folds, axis=0)    # (N,)

            # ── Write results ──
            outdir = ct.variant_dir(v)
            out_path = os.path.join(outdir, "region_variants.tsv")
            with open(out_path, "w", newline="") as f:
                writer = csv.writer(f, delimiter="\t")
                writer.writerow([
                    "chrom", "pos_0based", "pos_1based", "ref", "alt", "rsid",
                    "gnomad_af", "maf", "pred_log2fc", "pred_log2fc_std",
                    "r2_with_index", "is_index", "dist_to_index",
                ])
                for i, sv in enumerate(scored):
                    gv = sv["gv"]
                    is_index = (gv["pos_0based"] == pos and gv["alt"] == alt)
                    writer.writerow([
                        chrom, gv["pos_0based"], gv["pos_1based"],
                        gv["ref"], gv["alt"], gv["rsid"],
                        f"{gv['gnomad_af']:.6f}", f"{gv['maf']:.6f}",
                        f"{mean_log2fc[i]:.6f}", f"{std_log2fc[i]:.6f}",
                        f"{sv['r2']:.4f}" if not np.isnan(sv["r2"]) else "",
                        str(is_index),
                        gv["pos_0based"] - pos,
                    ])

            total_variants_scored += n_to_score
            elapsed_snp = time.time() - t_snp
            print(f"    Done: {n_to_score} variants → {out_path} ({elapsed_snp:.0f}s)")

            all_summaries.append({
                "snp_id_full": row["snp_id_full"],
                "level": key, "group": cell_type,
                "n_common_variants": n_to_score,
                "ld_available": str(ld_available),
                "output_path": out_path,
            })

    # ── Batch summary ──
    if all_summaries:
        batch_dir = cfg.make_batch_dir("015_region")
        summary_path = os.path.join(batch_dir, "summary.csv")
        with open(summary_path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=all_summaries[0].keys())
            writer.writeheader()
            writer.writerows(all_summaries)
        print(f"\nBatch summary: {summary_path}")

    elapsed = time.time() - t_start
    print(f"\nDone. {total_variants_scored} total variants scored "
          f"across {len(all_summaries)} index SNPs in {elapsed:.0f}s "
          f"({elapsed/60:.1f} min)")


if __name__ == "__main__":
    main()
