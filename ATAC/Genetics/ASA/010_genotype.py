#!/usr/bin/env python3
"""010: Genotype inference at candidate SNPs."""

import os, sys
import time
import numpy as np
import pandas as pd
import pysam
from collections import defaultdict, Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing

from pipeline_config import (CFG, load_snps, get_donors, bam_path, vcf_path,
                              results_path, print_header, print_done)


def _count_bases(bam_file, snp_records):
    """Pileup one BAM at SNP positions, return {(chr, pos): {base: count}}."""
    counts = {}
    if not os.path.exists(bam_file):
        return counts
    bam = pysam.AlignmentFile(bam_file, "rb")
    for chrom, pos_0, pos_1 in snp_records:
        try:
            for col in bam.pileup(chrom, pos_0, pos_0 + 1, truncate=True,
                                   min_base_quality=20, min_mapping_quality=20):
                if col.pos != pos_0:
                    continue
                bc = {}
                for r in col.pileups:
                    if r.is_del or r.is_refskip or r.query_position is None:
                        continue
                    base = r.alignment.query_sequence[r.query_position].upper()
                    if base in "ACGT":
                        bc[base] = bc.get(base, 0) + 1
                if bc:
                    counts[(chrom, pos_1)] = bc
        except ValueError:
            pass
    bam.close()
    return counts


def _worker(args):
    return args[0], _count_bases(args[0], args[1])


def main():
    print_header("010: Genotype")
    OUT = results_path("genotype")

    geno_matrix = os.path.join(OUT, "genotype_matrix.tsv")
    if os.path.exists(geno_matrix):
        print(f"Genotype matrix already exists: {geno_matrix}")
        print("Skipping 010. To re-run, delete the file:")
        print(f"  rm {geno_matrix}")
        print_done("010: Genotype (cached)", OUT)
        return

    snps = load_snps()
    donors = get_donors()
    print(f"Donors: {len(donors)}")

    MIN_READS = CFG["GENOTYPE_MIN_READS"]
    HOM_REF = CFG["GENOTYPE_HOM_REF_THRESH"]
    HOM_ALT = CFG["GENOTYPE_HOM_ALT_THRESH"]
    print(f"Genotyping params: MIN_READS={MIN_READS}, HOM_REF≤{HOM_REF}, HOM_ALT≥{HOM_ALT}")

    snp_records = [(r["chr"], r["pos_0based"], r["pos"]) for _, r in snps.iterrows()]

    # ── 1. Parse VCFs ────────────────────────────────────────────────────────
    vcf_genotypes = {}  # {(chr, pos): {donor: gt}}
    vcf_donors = []
    for donor in donors:
        vp = vcf_path(donor)
        if vp is None:
            continue
        vcf_donors.append(donor)
        with open(vp) as f:
            for line in f:
                if line.startswith("#"):
                    continue
                fields = line.strip().split("\t")
                chrom = fields[0] if fields[0].startswith("chr") else "chr" + fields[0]
                pos = int(fields[1])
                fmt = fields[8].split(":") if len(fields) > 8 else ["GT"]
                gt_idx = fmt.index("GT") if "GT" in fmt else 0
                gt_str = fields[9].split(":")[gt_idx].replace("|", "/") if len(fields) > 9 else "."
                gt = None
                if gt_str in ("0/0", "0"): gt = 0
                elif gt_str in ("0/1", "1/0"): gt = 1
                elif gt_str in ("1/1", "1"): gt = 2
                if gt is not None:
                    vcf_genotypes.setdefault((chrom, pos), {})[donor] = gt
    print(f"VCF donors: {len(vcf_donors)}")
    for d in vcf_donors:
        n = sum(1 for k, v in vcf_genotypes.items() if d in v)
        print(f"  {d}: {n} genotyped SNPs")

    # ── 2. Count alleles from BAMs ───────────────────────────────────────────
    jobs = []
    bam_info = []
    for donor in donors:
        for mod in ["gex", "atac"]:
            bp = bam_path(donor, mod)
            if bp:
                if not os.path.exists(bp + ".bai"):
                    pysam.index(bp)
                jobs.append((bp, snp_records))
                bam_info.append((bp, donor, mod))

    N = min(multiprocessing.cpu_count(), CFG["N_WORKERS"])
    print(f"Processing {len(jobs)} BAMs across {len(donors)} donors ({N} workers)...")

    per_bam_counts = {}
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=N) as executor:
        futures = {executor.submit(_worker, j): i for i, j in enumerate(jobs)}
        done = 0
        for future in as_completed(futures):
            path, counts = future.result()
            per_bam_counts[path] = counts
            done += 1
            elapsed = time.time() - t0
            donor_mod = next((f"{d}_{m}" for p, d, m in bam_info if p == path), "?")
            n_snps_hit = len(counts)
            print(f"  [{done}/{len(jobs)}] {donor_mod}: {n_snps_hit} SNPs with reads ({elapsed:.0f}s)")

    # Aggregate per donor (combined across modalities)
    donor_counts = defaultdict(lambda: defaultdict(Counter))
    # Also keep per-donor-per-modality counts for the benchmarking in 020
    donor_mod_counts = defaultdict(lambda: defaultdict(lambda: defaultdict(Counter)))
    for path, donor, mod in bam_info:
        for key, bc in per_bam_counts.get(path, {}).items():
            donor_counts[donor][key] += Counter(bc)
            donor_mod_counts[donor][mod][key] += Counter(bc)

    # ── 3. Determine alt alleles ─────────────────────────────────────────────
    pooled = defaultdict(Counter)
    for d in donors:
        for k, v in donor_counts[d].items():
            pooled[k] += v

    for _, row in snps.iterrows():
        key = (row["chr"], row["pos"])
        bc = pooled.get(key, Counter())
        ref = row["ref"]
        non_ref = {b: c for b, c in bc.items() if b != ref}
        snps.at[_, "alt_from_reads"] = max(non_ref, key=non_ref.get) if non_ref else None

    if "alt" not in snps.columns or snps["alt"].isna().all():
        snps["alt"] = snps["alt_from_reads"]

    # ── 4. Infer genotypes ───────────────────────────────────────────────────
    def infer_gt(af, total):
        if pd.isna(af) or total < MIN_READS:
            return np.nan
        if af <= HOM_REF: return 0
        elif af >= HOM_ALT: return 2
        else: return 1

    def infer_gt_from_counts(bc_counter, ref, alt):
        """Infer a genotype from a Counter of {base: count}."""
        ref_ct = bc_counter.get(ref, 0) if ref else 0
        alt_ct = bc_counter.get(alt, 0) if alt else 0
        total = ref_ct + alt_ct
        af = alt_ct / total if total > 0 else np.nan
        return infer_gt(af, total), ref_ct, alt_ct

    # Main genotype matrix: VCF takes precedence, fall back to combined reads
    geno_records, source_records = [], []
    # Read-only inferences (always inferred from reads, regardless of VCF)
    # One table per modality + "combined"; needed by 020 for concordance benchmarking
    read_geno_combined = []
    read_geno_gex = []
    read_geno_atac = []

    for _, row in snps.iterrows():
        chrom, pos, ref, alt = row["chr"], row["pos"], row["ref"], row["alt"]
        g = {"snp_id": row["snp_id"], "chr": chrom, "pos": pos, "ref": ref, "alt": alt}
        s = {"snp_id": row["snp_id"]}
        gr_comb = {"snp_id": row["snp_id"]}
        gr_gex = {"snp_id": row["snp_id"]}
        gr_atac = {"snp_id": row["snp_id"]}
        for d in donors:
            # Main matrix: VCF if available, else combined reads
            vcf_gt = vcf_genotypes.get((chrom, pos), {}).get(d)
            if vcf_gt is not None:
                g[d] = vcf_gt
                s[d] = "vcf"
            else:
                bc = donor_counts[d].get((chrom, pos), Counter())
                gt, _, _ = infer_gt_from_counts(bc, ref, alt)
                g[d] = gt
                s[d] = "reads"

            # Read-inferred (always computed) — for benchmarking
            bc_comb = donor_counts[d].get((chrom, pos), Counter())
            gt_comb, _, _ = infer_gt_from_counts(bc_comb, ref, alt)
            gr_comb[d] = gt_comb

            bc_gex = donor_mod_counts[d]["gex"].get((chrom, pos), Counter())
            gt_gex, _, _ = infer_gt_from_counts(bc_gex, ref, alt)
            gr_gex[d] = gt_gex

            bc_atac = donor_mod_counts[d]["atac"].get((chrom, pos), Counter())
            gt_atac, _, _ = infer_gt_from_counts(bc_atac, ref, alt)
            gr_atac[d] = gt_atac

        geno_records.append(g)
        source_records.append(s)
        read_geno_combined.append(gr_comb)
        read_geno_gex.append(gr_gex)
        read_geno_atac.append(gr_atac)

    geno_df = pd.DataFrame(geno_records)
    source_df = pd.DataFrame(source_records)
    read_geno_combined_df = pd.DataFrame(read_geno_combined)
    read_geno_gex_df = pd.DataFrame(read_geno_gex)
    read_geno_atac_df = pd.DataFrame(read_geno_atac)

    # ── 5. Save ──────────────────────────────────────────────────────────────
    snps.to_csv(os.path.join(OUT, "snp_master.tsv"), sep="\t", index=False)
    geno_df.to_csv(os.path.join(OUT, "genotype_matrix.tsv"), sep="\t", index=False)
    source_df.to_csv(os.path.join(OUT, "genotype_source_matrix.tsv"), sep="\t", index=False)
    # Read-only matrices (used by 020 for benchmarking)
    read_geno_combined_df.to_csv(os.path.join(OUT, "genotype_matrix_reads_combined.tsv"),
                                  sep="\t", index=False)
    read_geno_gex_df.to_csv(os.path.join(OUT, "genotype_matrix_reads_gex.tsv"),
                            sep="\t", index=False)
    read_geno_atac_df.to_csv(os.path.join(OUT, "genotype_matrix_reads_atac.tsv"),
                              sep="\t", index=False)

    n_poly = (geno_df[donors].nunique(axis=1) > 1).sum()
    print(f"\nSNPs: {len(snps)}, Polymorphic: {n_poly}")
    print(f"VCF donors: {len(vcf_donors)}, Read-inferred: {len(donors) - len(vcf_donors)}")

    print(f"\nGenotypes per donor:")
    for d in donors:
        vals = geno_df[d].dropna()
        n0 = (vals == 0).sum()
        n1 = (vals == 1).sum()
        n2 = (vals == 2).sum()
        n_na = len(geno_df) - len(vals)
        src = source_df[d].iloc[0] if len(source_df) > 0 else "?"
        print(f"  {d} ({src}): {n0} hom_ref, {n1} het, {n2} hom_alt, {n_na} missing")

    print_done("010: Genotype", OUT)


if __name__ == "__main__":
    main()
