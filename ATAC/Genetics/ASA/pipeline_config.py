"""
scGenetics — Pipeline configuration loader.

Single configuration module for the entire pipeline.
All scripts should import from here:

    from pipeline_config import CFG, load_snps, load_metadata, load_matrix
"""

import os
import subprocess
import numpy as np
import pandas as pd


# ─── Source config.sh ────────────────────────────────────────────────────────

def _load_config():
    """Find and source config.sh, returning all exported variables."""
    for candidate in [
        os.path.join(os.path.dirname(os.path.abspath(__file__)), "config.sh"),
        os.path.join(os.getcwd(), "config.sh"),
    ]:
        if os.path.exists(candidate):
            break
    else:
        raise FileNotFoundError("config.sh not found in script directory or working directory")
    result = subprocess.run(
        f'set -a && source "{candidate}" && env',
        shell=True, capture_output=True, text=True, executable="/bin/bash")
    env = {}
    for line in result.stdout.splitlines():
        if "=" in line:
            k, _, v = line.partition("=")
            env[k] = v
    return env

_raw = _load_config()

CFG = {
    # Analysis levels — auto-discovered from cells.csv if not set
    "ANALYSIS_LEVELS":  _raw.get("ANALYSIS_LEVELS", "").split() or None,

    # Large files (absolute)
    "EXPRESSION_PATH":  _raw.get("EXPRESSION_PATH", ""),
    "EXPRESSION_KEY":   _raw.get("EXPRESSION_KEY", ""),
    "PEAKS_PATH":       _raw.get("PEAKS_PATH", ""),
    "PEAKS_KEY":        _raw.get("PEAKS_KEY", ""),

    # Reference
    "REF_FASTA":        _raw.get("REF_FASTA", ""),
    "GTF_PATH":         _raw.get("GTF_PATH", ""),
    "STAR_INDEX":       _raw.get("STAR_INDEX", ""),

    # WASP + tools
    "WASP_SCRIPTS":     _raw.get("WASP_SCRIPTS", ""),
    "CONDA_ENV":        _raw.get("CONDA_ENV", "scGenetics"),

    # Genotyping
    "GENOTYPE_MIN_READS":    int(_raw.get("GENOTYPE_MIN_READS", 30)),
    "GENOTYPE_HOM_REF_THRESH": float(_raw.get("GENOTYPE_HOM_REF_THRESH", 0.20)),
    "GENOTYPE_HOM_ALT_THRESH": float(_raw.get("GENOTYPE_HOM_ALT_THRESH", 0.80)),

    # ASE/ASA
    "ASE_FDR_THRESH":       float(_raw.get("ASE_FDR_THRESH", 0.10)),
    "ASE_MIN_READS":        int(_raw.get("ASE_MIN_READS", 10)),
    "ASE_MIN_DONOR":        int(_raw.get("ASE_MIN_DONOR", 4)),
    "ASE_MIN_AGREE_FRAC":   float(_raw.get("ASE_MIN_AGREE_FRAC", 0.70)),

    # QTL
    "QTL_FDR_THRESH":             float(_raw.get("QTL_FDR_THRESH", 0.10)),
    "QTL_MIN_DONORS":             int(_raw.get("QTL_MIN_DONORS", 5)),
    "QTL_MIN_GENOTYPES":          int(_raw.get("QTL_MIN_GENOTYPES", 3)),
    "QTL_MIN_DONORS_PER_GENOTYPE": int(_raw.get("QTL_MIN_DONORS_PER_GENOTYPE", 3)),
    "QTL_MIN_CELLS_PER_DATUM":    int(_raw.get("QTL_MIN_CELLS_PER_DATUM", 10)),
    "QTL_MIN_MEAN_GENE_COUNT":    float(_raw.get("QTL_MIN_MEAN_GENE_COUNT", 1)),
    "QTL_MIN_MEAN_FRAG_COUNT":    float(_raw.get("QTL_MIN_MEAN_FRAG_COUNT", 1)),
    "QTL_PROXIMITY_WINDOW":       int(_raw.get("QTL_PROXIMITY_WINDOW", 2000)),

    # Compute
    "N_WORKERS":        int(_raw.get("N_WORKERS", 16)),

    # SLURM
    "STAGE1_PARTITION":  _raw.get("STAGE1_PARTITION", ""),
    "STAGE1_ACCOUNT":    _raw.get("STAGE1_ACCOUNT", ""),
    "STAGE1_CORES":      _raw.get("STAGE1_CORES", "16"),
    "STAGE1_TIME":       _raw.get("STAGE1_TIME", "2:00:00"),
    "STAGE2_PARTITION":  _raw.get("STAGE2_PARTITION", ""),
    "STAGE2_ACCOUNT":    _raw.get("STAGE2_ACCOUNT", ""),
    "STAGE2_CORES":      _raw.get("STAGE2_CORES", "16"),
    "STAGE2_TIME":       _raw.get("STAGE2_TIME", "12:00:00"),
    "WASP_PARTITION":    _raw.get("WASP_PARTITION", ""),
    "WASP_ACCOUNT":      _raw.get("WASP_ACCOUNT", ""),
    "WASP_GEX_CORES":   _raw.get("WASP_GEX_CORES", "4"),
    "WASP_ATAC_CORES":  _raw.get("WASP_ATAC_CORES", "1"),
    "WASP_TIME":         _raw.get("WASP_TIME", "1:00:00"),
    "SLURM_EMAIL":       _raw.get("SLURM_EMAIL", ""),
}


# ─── Path helpers ────────────────────────────────────────────────────────────

def data_path(*parts):
    return os.path.join("./data", *parts)

def results_path(*parts):
    p = os.path.join("./results", *parts)
    os.makedirs(os.path.dirname(p) if "." in os.path.basename(p) else p, exist_ok=True)
    return p


# ─── Data loaders ────────────────────────────────────────────────────────────

def load_snps():
    """Load SNP table from ./data/snps/snps.csv."""
    path = data_path("snps", "snps.csv")
    df = pd.read_csv(path)
    required = {"chr", "pos", "ref", "alt", "snp_id"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"snps.csv missing columns: {missing}")
    if not df["chr"].iloc[0].startswith("chr"):
        df["chr"] = "chr" + df["chr"].astype(str)
    df["pos"] = df["pos"].astype(int)
    df["pos_0based"] = df["pos"] - 1
    print(f"Loaded {len(df)} SNPs")
    return df


def load_metadata():
    """
    Load cell metadata from ./data/metadata/cells.csv.

    Required columns: barcode, donor.
    Any additional columns are treated as analysis levels.
    Always includes "bulk" as the first level.

    Returns: (DataFrame, donors list, levels list)
    """
    path = data_path("metadata", "cells.csv")
    df = pd.read_csv(path)
    required = {"barcode", "donor"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(f"cells.csv missing columns: {missing}")

    # Validate no duplicate barcodes
    dup_bc = df["barcode"].duplicated()
    if dup_bc.any():
        n_dup = dup_bc.sum()
        print(f"  WARNING: {n_dup} duplicate barcodes in cells.csv — dropping duplicates")
        df = df.drop_duplicates(subset=["barcode"], keep="first")

    donors = sorted(df["donor"].unique())

    # Discover levels: any column that isn't barcode or donor
    extra_cols = [c for c in df.columns if c not in ("barcode", "donor")]

    # Use config override if set, otherwise auto-discover
    if CFG["ANALYSIS_LEVELS"] is not None:
        levels = CFG["ANALYSIS_LEVELS"]
    else:
        levels = ["bulk"] + extra_cols

    if "bulk" not in levels:
        levels = ["bulk"] + levels

    print(f"Loaded {len(df):,} cells, {len(donors)} donors")
    print(f"Analysis levels: {', '.join(levels)}")
    return df, donors, levels
    
## ─── Add to pipeline_config.py ──────────────────────────────────────────────
## Paste these two functions alongside the existing load_metadata, load_snps, etc.

def load_donors():
    """
    Load donor-level metadata from ./data/metadata/donors.csv.

    Expected columns: donor (required), sex (optional), age (optional).
    Returns a DataFrame indexed by donor, or None if the file doesn't exist.
    """
    path = data_path("metadata", "donors.csv")
    if not os.path.exists(path):
        print("  donors.csv not found — no donor covariates")
        return None
    df = pd.read_csv(path)
    if "donor" not in df.columns:
        raise ValueError("donors.csv must have a 'donor' column")
    print(f"Loaded donor metadata: {len(df)} donors, "
          f"columns: {[c for c in df.columns if c != 'donor']}")
    return df.set_index("donor")


def build_donor_covariates(donor_meta):
    """
    Encode donor metadata into a numeric covariate dict for QTL mapping.

    Sex → 0/1 (Female/Male). Age → z-scored.
    Returns {donor_id: np.array([...])}, or None if no covariates available.
    Covariate order is always [sex, age] (whichever are present).
    """
    if donor_meta is None:
        return None, []

    covar_names = []
    frames = []

    if "sex" in donor_meta.columns:
        sex_enc = (donor_meta["sex"] == "Male").astype(float)
        frames.append(sex_enc.rename("sex_enc"))
        covar_names.append("sex")

    if "age" in donor_meta.columns:
        age = donor_meta["age"].astype(float)
        mu, sd = age.mean(), age.std()
        age_z = (age - mu) / (sd if sd > 0 else 1.0)
        frames.append(age_z.rename("age_z"))
        covar_names.append("age")

    if not frames:
        return None, []

    mat = pd.concat(frames, axis=1)
    covariates = {donor: mat.loc[donor].values for donor in mat.index}
    print(f"  Donor covariates: {', '.join(covar_names)}")
    return covariates, covar_names


def build_barcode_map(metadata):
    """
    Build a barcode → metadata lookup from cells.csv.

    Returns a DataFrame indexed by barcode with donor and all level columns.
    This is the canonical way to annotate barcodes throughout the pipeline —
    never merge with .obs from h5ad/h5mu objects.
    """
    return metadata.set_index("barcode")


def load_matrix(path, key="", in_memory=False):
    """
    Load an expression or peak matrix from h5ad or h5mu.

    Args:
        path: path to h5ad or h5mu file
        key: modality key for h5mu (e.g. "rna", "atac"). Empty for h5ad.
        in_memory: if True, load fully into memory. If False (default),
                   keep the matrix backed on disk. Backed mode saves RAM
                   but can be incompatible with some operations (e.g.
                   .sum() on _CSRDataset wrappers in newer anndata).

    Returns an AnnData object.
    """
    import scanpy as sc
    mode = None if in_memory else "r"

    if key:
        import mudata as md
        mdata = md.read_h5mu(path, backed=mode)
        adata = mdata[key]
    else:
        adata = sc.read_h5ad(path, backed=mode)

    # Force into memory if requested (handles cases where backed=None still
    # returns a backed view, or where we want a fully-realised copy)
    if in_memory and hasattr(adata, "isbacked") and adata.isbacked:
        adata = adata.to_memory()

    return adata


def get_donors():
    """Get sorted list of donors from BAM directory."""
    bam_dir = data_path("bams")
    donors = set()
    for f in os.listdir(bam_dir):
        if f.endswith("_gex.bam") or f.endswith("_atac.bam"):
            donors.add(f.rsplit("_", 1)[0])
    return sorted(donors)


def bam_path(donor, modality):
    """Get BAM path for a donor+modality. Returns None if not found."""
    p = data_path("bams", f"{donor}_{modality}.bam")
    return p if os.path.exists(p) else None


def wasp_bam_path(donor, modality):
    """Get WASP-filtered BAM path."""
    return results_path("wasp", "bams", f"{donor}_{modality}.wasp.bam")


def vcf_path(donor):
    """Get VCF path for a donor. Returns None if not found."""
    p = data_path("vcfs", f"{donor}.vcf")
    return p if os.path.exists(p) else None


def p2g_path(level):
    """Get P2G directory for an analysis level. Returns None if not found."""
    p = data_path("p2g", level)
    return p if os.path.isdir(p) else None


def get_level_groups(metadata, level):
    """
    Get the groups for an analysis level.

    Returns list of group names (or ["bulk"] for bulk level).
    """
    if level == "bulk":
        return ["bulk"]
    if level not in metadata.columns:
        raise ValueError(f"Analysis level '{level}' not found in cells.csv columns: "
                         f"{list(metadata.columns)}")
    return sorted(metadata[level].dropna().unique())


def print_header(name):
    print("\n" + "=" * 60)
    print(f"  {name}")
    print("=" * 60 + "\n")


def print_done(name, out_dir):
    print("\n" + "=" * 60)
    print(f"  {name} COMPLETE")
    print(f"  Outputs: {out_dir}")
    print("=" * 60)
