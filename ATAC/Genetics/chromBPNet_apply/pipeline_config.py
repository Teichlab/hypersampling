"""
pipeline_config.py — Shared configuration for all pipeline steps
=================================================================

Reads paths and parameters from environment variables set by config.sh.
Provides path-resolution helpers for any cell type.

Usage:
    source config.sh && python 010_score_variants.py ...

All paths have hardcoded defaults matching the current project layout,
so scripts also work without sourcing config.sh (for interactive use).
"""

import os
import re
import sys
from dataclasses import dataclass
from typing import List, Optional, Tuple

# ---------------------------------------------------------------------------
# Paths — from environment (set by config.sh), with defaults
# ---------------------------------------------------------------------------

PIPELINE_RESULTS = os.environ.get(
    "PIPELINE_RESULTS",
    "/path/to/data/projects/hypersampling/code/ATAC/chrombpnet/results")

REF_FASTA = os.environ.get(
    "REF_FASTA",
    "/path/to/refdata/software/cellranger/refdata-cellranger-arc-GRCh38-2020-A-2.0.0/fasta/genome.fa")

CHROMSIZES = os.environ.get(
    "CHROMSIZES",
    "/path/to/data/projects/hypersampling/code/ATAC/chromBPnet/data/hg38.chrom.sizes")

GTF_FILE = os.environ.get(
    "GTF_FILE",
    "/path/to/refdata/software/cellranger/refdata-gex-GRCh38-2020-A/genes/genes.gtf")

BIGWIG_DIR = os.environ.get(
    "BIGWIG_DIR",
    "/path/to/data/projects/hypersampling/data/ATAC/hypersampling_project/GroupBigWigs")

BIGWIG_SUFFIX = os.environ.get(
    "BIGWIG_SUFFIX",
    "-TileSize-50-normMethod-ReadsInTSS-ArchR.bw")

SCGENETICS_DIR = os.environ.get(
    "SCGENETICS_DIR",
    "/path/to/data/projects/hypersampling/code/ATAC/scGenetics_v3")
SCGENETICS_BAM_DIR = os.path.join(SCGENETICS_DIR, "data", "bams")
SCGENETICS_CELLS_CSV = os.path.join(SCGENETICS_DIR, "data", "metadata", "cells.csv")
SCGENETICS_GENOTYPE_MATRIX = os.path.join(SCGENETICS_DIR, "results", "genotype", "genotype_matrix.tsv")

P2G_DIR = os.environ.get(
    "P2G_DIR",
    "/path/to/data/projects/hypersampling/data/ATAC/p2g")

GEX_H5AD = os.environ.get(
    "GEX_H5AD",
    "/path/to/data/projects/hypersampling/data/GEX/objects/hypersampling_cell_state_annotated_12Nov2024___global_with_latent_variables___main.h5ad")

GNOMAD_VCF_DIR = os.environ.get(
    "GNOMAD_VCF_DIR",
    "/path/to/data/gnomad")

KG_VCF_DIR = os.environ.get("KG_VCF_DIR", "")
KG_POPULATION = os.environ.get("KG_POPULATION", "EUR")

MOTIF_DB_MEME = os.environ.get(
    "MOTIF_DB_MEME",
    "/path/to/data/is606/projects/thygenereg/data/analysis/crested/lvl4_merged_UCam/motif_db/motif_db.meme")

# Model parameters
N_FOLDS = int(os.environ.get("N_FOLDS", "5"))
INPUT_LEN = int(os.environ.get("INPUT_LEN", "2114"))

# Plot windows
LEVEL1_WINDOW = int(os.environ.get("LEVEL1_PLOT_WINDOW", "50000"))
LEVEL2_WINDOW = int(os.environ.get("LEVEL2_PLOT_WINDOW", "1000"))
LEVEL3_WINDOW = int(os.environ.get("LEVEL3_PLOT_WINDOW", "100"))

# P2G FDR for plotting
P2G_PLOT_FDR = float(os.environ.get("P2G_PLOT_FDR", "0.1"))
P2G_MIN_CORR = float(os.environ.get("P2G_MIN_CORR", "0.2"))
P2G_FDR = float(os.environ.get("P2G_FDR", "0.1"))

# Motif matching
TOMTOM_EVALUE = float(os.environ.get("TOMTOM_EVALUE", "0.05"))
MOTIF_WINDOW = int(os.environ.get("MOTIF_WINDOW", "20"))

# Common variant scoring
MAF_THRESHOLD = float(os.environ.get("MAF_THRESHOLD", "0.01"))
LEVEL1_SCORING_WINDOW = int(os.environ.get("LEVEL1_WINDOW", "50000"))

# Attribution
N_SHUFFLES = int(os.environ.get("N_SHUFFLES", "20"))

# ---------------------------------------------------------------------------
# Derived paths
# ---------------------------------------------------------------------------

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
RESULTS_DIR = os.path.join(SCRIPT_DIR, "results")


# ---------------------------------------------------------------------------
# Sequence helpers (shared across all steps)
# ---------------------------------------------------------------------------

BASE_TO_IDX = {"A": 0, "C": 1, "G": 2, "T": 3}
IDX_TO_BASE = {v: k for k, v in BASE_TO_IDX.items()}
COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C", "N": "N"}

import numpy as np

def one_hot_encode(seq):
    """Encode a DNA sequence as a (L, 4) float32 one-hot matrix."""
    mapping = np.zeros((256, 4), dtype=np.float32)
    for base, idx in BASE_TO_IDX.items():
        mapping[ord(base)] = np.eye(4, dtype=np.float32)[idx]
        mapping[ord(base.lower())] = np.eye(4, dtype=np.float32)[idx]
    return mapping[np.array([ord(c) for c in seq], dtype=np.uint8)]


def reverse_complement_ohe(ohe):
    """Reverse complement a (L, 4) one-hot matrix."""
    return ohe[::-1, ::-1].copy()


def jsd(p, q):
    """Jensen-Shannon divergence."""
    p = np.asarray(p, dtype=np.float64)
    q = np.asarray(q, dtype=np.float64)
    p = p / p.sum()
    q = q / q.sum()
    m = 0.5 * (p + q)
    eps = 1e-12
    kl_pm = np.sum(p * np.log2((p + eps) / (m + eps)))
    kl_qm = np.sum(q * np.log2((q + eps) / (m + eps)))
    return 0.5 * (kl_pm + kl_qm)


# ---------------------------------------------------------------------------
# COORDINATE CONVENTION — READ THIS
# ---------------------------------------------------------------------------
#
#   Input CSV (snp_id_full)     : 1-based, VCF/OpenTargets convention
#                                 e.g.  chr13:110307296:A_C
#                                       ^^^^^^^^^^^^^^^^
#                                       position 110307296 is 1-based
#
#   Internal (Variant.pos)      : 0-based, used for pysam, numpy indexing
#                                 parse_snp_id("chr13:110307296:A_C")
#                                   → (chr13, 110307295, A, C)
#                                                ^^^^^^^^^ 0-based
#
#   Folder names (Variant.label): 0-based
#                                 chr13_110307295_A_C
#
#   pysam.FastaFile.fetch()     : 0-based half-open  [start, end)
#   gnomAD / VCF                : 1-based
#   GTF                         : 1-based
#   BigWig / pyBigWig           : 0-based
#
# The single conversion happens in parse_snp_id(): subtract 1 from the
# colon-format position.  Every other function receives 0-based coordinates.
# ---------------------------------------------------------------------------

def parse_snp_id(snp_id_full):
    """
    Parse a SNP ID string into components.

    Colon-format (1-based input, converted to 0-based output):
        'chr13:110307296:A_C'  →  ('chr13', 110307295, 'A', 'C')
        'chr3:38725824_A_T'   →  ('chr3',  38725823,  'A', 'T')

    Underscore-only format (already 0-based, no conversion):
        'chr13_110307295_A_C' →  ('chr13', 110307295, 'A', 'C')

    Returns: (chrom, pos_0based, ref, alt)
    """
    snp_id_full = snp_id_full.strip()
    # Colon-format: chr3:38725824_A_T  or  chr3:38725824:A:C  (1-based → 0-based)
    m = re.match(r'^(chr\w+):(\d+)[_:]([ACGT])[_/:]([ACGT])$',
                 snp_id_full, re.IGNORECASE)
    if m:
        return m.group(1), int(m.group(2)) - 1, m.group(3).upper(), m.group(4).upper()
    # Underscore-only: chr3_38725823_A_T (already 0-based)
    m = re.match(r'^(chr\w+)_(\d+)_([ACGT])_([ACGT])$', snp_id_full, re.IGNORECASE)
    if m:
        return m.group(1), int(m.group(2)), m.group(3).upper(), m.group(4).upper()
    raise ValueError(f"Cannot parse SNP ID '{snp_id_full}'")


def variant_label(chrom, pos_0based, ref, alt):
    """Folder-name label using 0-based position: chr3_38725823_A_T"""
    return f"{chrom}_{pos_0based}_{ref}_{alt}"


def snp_id_1based(chrom, pos_0based, ref, alt):
    """Reconstruct 1-based snp_id_full for display/output: chr3:38725824_A_T"""
    return f"{chrom}:{pos_0based + 1}_{ref}_{alt}"


def validate_ref_allele(fasta, chrom, pos_0based, expected_ref):
    """
    Check that the genome base at (chrom, pos_0based) matches expected_ref.
    Returns (matches: bool, actual_base: str).

    This is the critical sanity check for coordinate correctness: if the
    genome base doesn't match the REF allele, the coordinate conversion
    is wrong and all downstream results will be meaningless.
    """
    actual = fasta.fetch(chrom, pos_0based, pos_0based + 1).upper()
    return actual == expected_ref.upper(), actual


# ---------------------------------------------------------------------------
# Variant dataclass
# ---------------------------------------------------------------------------

@dataclass
class Variant:
    """A single-nucleotide variant."""
    chrom: str
    pos: int          # 0-based
    ref: str
    alt: str
    rsid: str = ""

    @property
    def label(self):
        return variant_label(self.chrom, self.pos, self.ref, self.alt)

    @property
    def display(self):
        return f"{self.chrom}:{self.pos:,} {self.ref}>{self.alt}"

    def __post_init__(self):
        self.ref = self.ref.upper()
        self.alt = self.alt.upper()
        assert len(self.ref) == 1 and self.ref in "ACGT", f"bad ref: '{self.ref}'"
        assert len(self.alt) == 1 and self.alt in "ACGT", f"bad alt: '{self.alt}'"
        assert self.ref != self.alt, "ref and alt must differ"


# ---------------------------------------------------------------------------
# Cell-type path resolver
# ---------------------------------------------------------------------------

class CellType:
    """Resolve all paths for a given cell type."""

    def __init__(self, cell_type, cell_type_key):
        self.cell_type = cell_type
        self.cell_type_key = cell_type_key

        self.pipeline_dir = os.path.join(PIPELINE_RESULTS, cell_type_key, cell_type)
        self.models_dir = os.path.join(self.pipeline_dir, "models")
        self.peaks_dir = os.path.join(self.pipeline_dir, "peaks")
        self.peaks_file = os.path.join(self.peaks_dir, f"{cell_type}__peaks_formatted.narrowPeak")

        self.analysis_dir = os.path.join(RESULTS_DIR, cell_type_key, cell_type)

    @property
    def display(self):
        return f"{self.cell_type} ({self.cell_type_key})"

    @property
    def bigwig_path(self):
        return os.path.join(BIGWIG_DIR, self.cell_type_key,
                            f"{self.cell_type}{BIGWIG_SUFFIX}")

    def sibling_bigwigs(self):
        """All BigWigs under this annotation key. Focal cell type first."""
        key_dir = os.path.join(BIGWIG_DIR, self.cell_type_key)
        if not os.path.isdir(key_dir):
            return []
        items = []
        for fn in sorted(os.listdir(key_dir)):
            if not fn.endswith(BIGWIG_SUFFIX):
                continue
            ct_name = fn[:-len(BIGWIG_SUFFIX)]
            items.append((ct_name, os.path.join(key_dir, fn)))
        items.sort(key=lambda x: (x[0] != self.cell_type, x[0]))
        return items

    def model_path(self, fold):
        return os.path.join(self.models_dir, f"fold_{fold}", "models", "chrombpnet_nobias.h5")

    def available_folds(self):
        return [f for f in range(N_FOLDS) if os.path.exists(self.model_path(f))]

    def variant_dir(self, variant):
        """Per-variant output: results/<key>/<ct>/variants/<label>/"""
        d = os.path.join(self.analysis_dir, "variants", variant.label)
        os.makedirs(d, exist_ok=True)
        return d

    def validate(self):
        errors = []
        if not os.path.isdir(self.pipeline_dir):
            errors.append(f"Pipeline dir missing: {self.pipeline_dir}")
        if not os.path.isdir(self.models_dir):
            errors.append(f"Models dir missing: {self.models_dir}")
        n_models = len(self.available_folds())
        if n_models == 0:
            errors.append(f"No models in {self.models_dir}")
        if errors:
            for e in errors:
                print(f"  ERROR: {e}", file=sys.stderr)
            return False
        return True


# ---------------------------------------------------------------------------
# CSV loading (used by every step)
# ---------------------------------------------------------------------------

def load_input_csv(csv_path):
    """
    Load the input CSV. Returns list of dicts with standardised keys.
    Each row becomes: {chrom, pos, ref, alt, level, group, snp_id_full, ...extras}
    """
    import csv as csv_mod
    rows = []
    with open(csv_path, encoding="utf-8-sig") as f:
        reader = csv_mod.DictReader(f)
        required = {"snp_id_full", "level", "group"}
        if not required.issubset(set(reader.fieldnames)):
            raise ValueError(f"CSV missing columns: {required - set(reader.fieldnames)}")
        for row_num, row in enumerate(reader, start=2):
            snp_id = row["snp_id_full"].strip()
            try:
                chrom, pos, ref, alt = parse_snp_id(snp_id)
            except ValueError as e:
                print(f"  WARNING: row {row_num}: {e} — skipping", file=sys.stderr)
                continue
            entry = {
                "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
                "level": row["level"].strip(),
                "group": row["group"].strip(),
                "snp_id_full": snp_id,
            }
            # Carry through any extra columns
            for k, v in row.items():
                if k not in entry and k not in ("snp_id_full", "level", "group"):
                    entry[k] = v.strip() if isinstance(v, str) else v
            rows.append(entry)
    return rows


# ---------------------------------------------------------------------------
# Batch directory helpers
# ---------------------------------------------------------------------------

def make_batch_dir(step_name):
    """Create and return a timestamped batch directory."""
    from datetime import datetime
    ts = datetime.now().strftime("%Y-%m-%d_%H%M%S")
    d = os.path.join(RESULTS_DIR, step_name, "batch", ts)
    os.makedirs(d, exist_ok=True)
    return d


def find_latest_batch(step_name):
    """Find the most recent batch directory for a step."""
    batch_dir = os.path.join(RESULTS_DIR, step_name, "batch")
    if not os.path.isdir(batch_dir):
        return None
    batches = sorted(os.listdir(batch_dir))
    return os.path.join(batch_dir, batches[-1]) if batches else None


# ---------------------------------------------------------------------------
# Peak helpers
# ---------------------------------------------------------------------------

def load_peaks(peaks_file):
    """Load peaks from narrowPeak file. Returns list of (chrom, start, end, idx)."""
    peaks = []
    if not os.path.exists(peaks_file):
        return peaks
    with open(peaks_file) as f:
        for idx, line in enumerate(f):
            cols = line.strip().split("\t")
            peaks.append((cols[0], int(cols[1]), int(cols[2]), idx))
    return peaks


def check_peak_overlap(peaks, chrom, pos):
    """Check whether a position falls inside any peak. Returns dict."""
    result = {"in_peak": False, "peak_start": None, "peak_end": None}
    for pk_chrom, pk_start, pk_end, _ in peaks:
        if pk_chrom == chrom and pk_start <= pos < pk_end:
            result.update({"in_peak": True, "peak_start": pk_start, "peak_end": pk_end})
            break
    return result


# ---------------------------------------------------------------------------
# P2G link loading
# ---------------------------------------------------------------------------

def load_p2g_links(chrom, start, end, cell_type, cell_type_key):
    """Load P2G links overlapping a genomic window."""
    import subprocess
    ct_path = os.path.join(P2G_DIR, cell_type_key, f"{cell_type}.csv")
    if not os.path.exists(ct_path):
        ct_path = os.path.join(P2G_DIR, "global.csv")
    if not os.path.exists(ct_path):
        return []

    try:
        result = subprocess.run(["grep", f"{chrom}_", ct_path],
                                capture_output=True, text=True, timeout=30)
        lines = result.stdout.strip().split("\n")
    except Exception:
        return []
    if not lines or lines == [""]:
        return []

    with open(ct_path) as f:
        header = f.readline().strip().strip('"').split('","')
        header = [h.strip('"') for h in header]
    col_map = {h: i for i, h in enumerate(header)}
    needed = {"geneName", "peakName", "Correlation", "FDR"}
    if not needed.issubset(col_map.keys()):
        return []

    # Check for distToTSS column
    has_dist = "distToTSS" in col_map

    links = []
    for line in lines:
        fields = [f.strip('"') for f in line.strip().split(",")]
        if len(fields) <= max(col_map[x] for x in needed):
            continue
        peak_name = fields[col_map["peakName"]]
        try:
            pk_chrom, coords = peak_name.rsplit("_", 1)
            if pk_chrom != chrom:
                continue
            pk_start, pk_end = map(int, coords.split("-"))
        except Exception:
            continue
        if pk_end < start or pk_start > end:
            continue
        try:
            corr = float(fields[col_map["Correlation"]])
            fdr = float(fields[col_map["FDR"]])
        except ValueError:
            continue
        dist_to_tss = None
        if has_dist:
            try:
                dist_to_tss = int(float(fields[col_map["distToTSS"]]))
            except (ValueError, IndexError):
                pass
        links.append({
            "gene_name": fields[col_map["geneName"]],
            "peak_start": pk_start, "peak_end": pk_end,
            "peak_center": (pk_start + pk_end) // 2,
            "correlation": corr, "fdr": fdr,
            "dist_to_tss": dist_to_tss,
        })
    return links


# ---------------------------------------------------------------------------
# Gene annotation loading
# ---------------------------------------------------------------------------

def load_genes(chrom, start, end, gtf_file=None):
    """Load genes and exons from GTF for a genomic window."""
    if gtf_file is None:
        gtf_file = GTF_FILE
    if not os.path.exists(gtf_file):
        return {}, {}
    import gzip
    genes = {}
    exons = {}
    opener = gzip.open if gtf_file.endswith(".gz") else open
    with opener(gtf_file, "rt") as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[0] != chrom:
                continue
            feature = fields[2]
            f_start = int(fields[3])
            f_end = int(fields[4])
            attrs = fields[8]
            gene_name = ""
            gene_type = ""
            for attr in attrs.split(";"):
                attr = attr.strip()
                if attr.startswith("gene_name") and '"' in attr:
                    gene_name = attr.split('"')[1]
                elif attr.startswith("gene_type") and '"' in attr:
                    gene_type = attr.split('"')[1]
            if not gene_name:
                continue
            if feature == "gene":
                if f_end < start or f_start > end:
                    continue
                genes[gene_name] = {
                    "start": f_start, "end": f_end,
                    "strand": fields[6], "gene_type": gene_type}
                exons.setdefault(gene_name, [])
            elif feature == "exon" and gene_name in genes:
                exons[gene_name].append((f_start, f_end))
    for gn in exons:
        exons[gn] = sorted(set(exons[gn]))
    return genes, exons


# ---------------------------------------------------------------------------
# gnomAD query
# ---------------------------------------------------------------------------

def query_gnomad(chrom, start_1based, end_1based, maf_threshold=0.01):
    """Query gnomAD VCF for SNPs. Returns list of dicts."""
    import subprocess
    vcf_path = os.path.join(GNOMAD_VCF_DIR,
                            f"gnomad.genomes.v4.1.sites.{chrom}.vcf.bgz")
    if not os.path.exists(vcf_path):
        print(f"  WARNING: gnomAD VCF not found: {vcf_path}")
        return []
    region = f"{chrom}:{start_1based}-{end_1based}"
    try:
        result = subprocess.run(["tabix", vcf_path, region],
                                capture_output=True, text=True, timeout=60)
        if result.returncode != 0:
            return []
    except (FileNotFoundError, subprocess.TimeoutExpired):
        return []

    variants = []
    for line in result.stdout.strip().split("\n"):
        if not line:
            continue
        fields = line.split("\t")
        if len(fields) < 8:
            continue
        vcf_ref = fields[3]
        vcf_alts = fields[4].split(",")
        vcf_info = fields[7]
        af_values = []
        for part in vcf_info.split(";"):
            if part.startswith("AF="):
                af_values = part[3:].split(",")
                break
        for i, alt in enumerate(vcf_alts):
            if len(vcf_ref) != 1 or len(alt) != 1 or alt not in "ACGT":
                continue
            af = float(af_values[i]) if i < len(af_values) else np.nan
            maf = min(af, 1 - af) if not np.isnan(af) else np.nan
            if np.isnan(maf) or maf < maf_threshold:
                continue
            variants.append({
                "chrom": fields[0], "pos_1based": int(fields[1]),
                "pos_0based": int(fields[1]) - 1,
                "rsid": fields[2] if fields[2] != "." else "",
                "ref": vcf_ref, "alt": alt,
                "gnomad_af": af, "maf": maf,
            })
    return variants


# ---------------------------------------------------------------------------
# Genotype helpers
# ---------------------------------------------------------------------------

_genotype_cache = None

def load_genotype_matrix():
    global _genotype_cache
    if _genotype_cache is not None:
        return _genotype_cache
    import pandas as pd
    path = SCGENETICS_GENOTYPE_MATRIX
    if not os.path.exists(path):
        print(f"  WARNING: genotype matrix not found: {path}", file=sys.stderr)
        _genotype_cache = pd.DataFrame()
        return _genotype_cache
    _genotype_cache = pd.read_csv(path, sep="\t", index_col="snp_id")
    return _genotype_cache


def get_het_donors(chrom, pos_1based, ref, alt):
    geno = load_genotype_matrix()
    if geno.empty:
        return []
    snp_id = f"{chrom}:{pos_1based}"
    if snp_id not in geno.index:
        return []
    row = geno.loc[snp_id]
    donor_cols = [c for c in geno.columns if c not in ("chr", "pos", "ref", "alt")]
    return [d for d in donor_cols if row.get(d) == 1.0]


def get_donor_genotypes(chrom, pos_1based, ref, alt):
    """Return {donor: genotype_label} e.g. {"D001": "G/G", "D002": "G/A"}."""
    geno = load_genotype_matrix()
    if geno.empty:
        return {}
    snp_id = f"{chrom}:{pos_1based}"
    if snp_id not in geno.index:
        return {}
    row = geno.loc[snp_id]
    donor_cols = [c for c in geno.columns if c not in ("chr", "pos", "ref", "alt")]
    genotypes = {}
    for donor in donor_cols:
        val = row.get(donor)
        if val == 0.0:
            genotypes[donor] = f"{ref}/{ref}"
        elif val == 1.0:
            genotypes[donor] = f"{ref}/{alt}"
        elif val == 2.0:
            genotypes[donor] = f"{alt}/{alt}"
    return genotypes


# ---------------------------------------------------------------------------
# CLI: python pipeline_config.py — list available cell types
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    print(f"Pipeline results: {PIPELINE_RESULTS}")
    print(f"Analysis results: {RESULTS_DIR}")
    print(f"Reference genome: {REF_FASTA}")
    for key in sorted(os.listdir(PIPELINE_RESULTS)):
        key_path = os.path.join(PIPELINE_RESULTS, key)
        if not os.path.isdir(key_path) or key == "shared":
            continue
        for ct in sorted(os.listdir(key_path)):
            ct_path = os.path.join(key_path, ct)
            if os.path.isdir(ct_path):
                n = len(CellType(ct, key).available_folds())
                print(f"  {key}/{ct}  ({n}/{N_FOLDS} models)")
