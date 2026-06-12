#!/usr/bin/env python3
"""Match BAM donors to VCF samples by genotype concordance at target SNPs."""

import pysam
import os
import pandas as pd
from collections import Counter
from glob import glob
from multiprocessing import Pool, cpu_count

pysam.set_verbosity(0)

VCF_PATH = "/path/to/data/projects/hypersampling/code/ATAC/genotype/data/genotype_array_hg38.vcf"
BAM_DIR = "./results/bams"
SNP_PATH = "./results/snps.csv"
OUT_DIR = "./results"

# ── Step 1: Load target SNPs and parse VCF ────────────────────────

target_snps = pd.read_csv(SNP_PATH)
target_keys = set(zip(target_snps["chr"], target_snps["pos"]))
print(f"Target SNPs: {len(target_keys)}")

vcf = pysam.VariantFile(VCF_PATH)
vcf_samples = list(vcf.header.samples)

# {(chrom, pos): {"alleles": (ref, alt), "genotypes": {sample: (base, base)}}}
sites = {}
for rec in vcf:
    if not rec.alts or len(rec.alts) != 1:
        continue
    key = (rec.chrom, rec.pos)
    if key not in target_keys:
        continue
    alleles = (rec.ref, rec.alts[0])
    gt_dict = {}
    for sample in vcf_samples:
        gt = rec.samples[sample]["GT"]
        if None not in gt:
            gt_dict[sample] = tuple(sorted([alleles[gt[0]], alleles[gt[1]]]))
    sites[key] = {"alleles": alleles, "genotypes": gt_dict}

vcf.close()
print(f"Matched {len(sites)} / {len(target_keys)} target SNPs in VCF ({len(vcf_samples)} samples)")

# ── Step 2: Parallel BAM genotyping ──────────────────────────────

_site_keys = None

def _init_worker(site_keys):
    global _site_keys
    _site_keys = site_keys

def _genotype_one_bam(bam_path):
    """Pileup a single BAM at target SNP sites."""
    bam = pysam.AlignmentFile(bam_path, "rb")
    gt_calls = {}
    for chrom, pos in _site_keys:
        base_counts = Counter()
        try:
            for col in bam.pileup(
                contig=chrom, start=pos - 1, stop=pos,
                min_mapping_quality=20, min_base_quality=20, truncate=True,
            ):
                if col.reference_pos == pos - 1:
                    for read in col.pileups:
                        if not read.is_del and not read.is_refskip:
                            base = read.alignment.query_sequence[read.query_position]
                            base_counts[base] += 1
        except ValueError:
            continue

        total = sum(base_counts.values())
        if total < 3:
            continue

        top = base_counts.most_common(2)
        if len(top) == 1 or top[1][1] / total < 0.15:
            gt_calls[(chrom, pos)] = (top[0][0], top[0][0])
        else:
            gt_calls[(chrom, pos)] = tuple(sorted([top[0][0], top[1][0]]))

    bam.close()
    return bam_path, gt_calls

# ── Step 3: Run and compare ──────────────────────────────────────

bam_files = sorted(glob(os.path.join(BAM_DIR, "*.bam")))
print(f"Found {len(bam_files)} BAM files")

site_keys = list(sites.keys())
n_workers = min(cpu_count(), len(bam_files))

print(f"Genotyping with {n_workers} workers...")
bam_genotypes = {}
with Pool(n_workers, initializer=_init_worker, initargs=(site_keys,)) as pool:
    for bam_path, gt_calls in pool.imap_unordered(_genotype_one_bam, bam_files):
        bam_name = os.path.basename(bam_path).replace(".bam", "")
        bam_genotypes[bam_name] = gt_calls
        print(f"  {bam_name}: {len(gt_calls)} / {len(sites)} sites called")

print(f"\nComparing to {len(vcf_samples)} VCF samples...")

results = []
for bam_name, bam_gt in sorted(bam_genotypes.items()):
    donor = bam_name.split("_")[0]
    for vcf_sample in vcf_samples:
        concordant = 0
        compared = 0
        for site_key, bam_alleles in bam_gt.items():
            vcf_gt = sites[site_key]["genotypes"].get(vcf_sample)
            if vcf_gt is None:
                continue
            compared += 1
            if bam_alleles == vcf_gt:
                concordant += 1
        results.append({
            "bam": bam_name,
            "donor": donor,
            "vcf_sample": vcf_sample,
            "concordant": concordant,
            "compared": compared,
            "concordance": concordant / compared if compared > 0 else 0,
        })

# ── Step 4: Summary and save ────────────────────────────────────

df = pd.DataFrame(results)

best_matches = (
    df.loc[df.groupby("bam")["concordance"].idxmax(),
           ["bam", "donor", "vcf_sample", "concordance", "compared"]]
    .reset_index(drop=True)
)
print("\n" + best_matches.to_string())

df.to_csv(os.path.join(OUT_DIR, "genotype_concordance_all.csv"), index=False)
best_matches.to_csv(os.path.join(OUT_DIR, "genotype_best_matches.csv"), index=False)
print(f"\nSaved to {OUT_DIR}/genotype_concordance_all.csv and genotype_best_matches.csv")
