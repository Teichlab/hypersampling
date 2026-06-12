#!/usr/bin/env python3
"""100: eQTL mapping via P2G links + proximity fallback.

Revised for speed:
  1. Proximity pairs computed ONCE, vectorised (not per-group iterrows).
  2. P2G pairs loaded once per (level, group) via a vectorised overlap join.
  3. Donor-level expression via a single sparse matmul per group
     (G @ X → n_donors × n_genes), instead of slicing rna.X per donor.
  4. Batched linear regression: all SNP-gene pairs for a group tested
     in one vectorised call instead of scipy.stats.linregress per pair.
  5. Group-level parallelism with joblib (each group is independent).
  6. Donor covariates (sex, age) via Frisch-Waugh-Lovell residualisation.

Notes:
  - We keep rna.X backed on disk and let each worker read only the
    cell-slice it needs. This avoids pickling a large dense/sparse
    matrix to every worker. For very large matrices, this is usually
    faster than in_memory + IPC.
  - Set OMP_NUM_THREADS=1, MKL_NUM_THREADS=1 in the submit script
    to prevent oversubscription when running with many workers.
"""

import os
import time
import numpy as np
import pandas as pd
import scipy.sparse as sps
from scipy import stats
from collections import defaultdict
from statsmodels.stats.multitest import multipletests
from joblib import Parallel, delayed
import warnings; warnings.filterwarnings("ignore")

from pipeline_config import (CFG, load_snps, load_metadata, load_matrix, p2g_path,
                              load_donors, build_donor_covariates,
                              build_barcode_map, get_level_groups,
                              results_path, print_header, print_done)


# ─── GTF / coords ────────────────────────────────────────────────────────────

def load_gene_coords(gtf_path):
    """Parse gene name → (chr, start, end, strand) from GTF."""
    coords = {}
    with open(gtf_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            fields = line.strip().split("\t")
            if len(fields) < 9 or fields[2] != "gene":
                continue
            chrom = fields[0]
            if not chrom.startswith("chr"):
                continue
            strand = fields[6]
            gn = None
            for attr in fields[8].split(";"):
                attr = attr.strip()
                if attr.startswith("gene_name"):
                    gn = attr.split('"')[1]
                    break
            if gn:
                coords[gn] = (chrom, int(fields[3]), int(fields[4]), strand)
    return coords


# ─── Pair building (vectorised) ──────────────────────────────────────────────

def build_proximity_pairs(snps, gene_coords, window):
    """
    Build SNP-gene proximity pairs in one vectorised pass.

    Depends only on SNPs + GTF + window → computed ONCE per run,
    reused across all levels/groups.
    """
    gc = pd.DataFrame(
        [{"gene": g, "chr": c, "tss": s if strand == "+" else e}
         for g, (c, s, e, strand) in gene_coords.items()]
    )
    merged = snps[["snp_id", "chr", "pos"]].merge(gc, on="chr")
    merged["tss_dist"] = (merged["pos"] - merged["tss"]).abs()
    prox = merged.loc[merged["tss_dist"] <= window, ["snp_id", "gene", "tss_dist"]].copy()
    prox["source"] = "proximity"
    return prox.reset_index(drop=True)


def parse_peak_coords(peaks):
    """Vectorised parse of 'chr:start-end' (or '_' separated) → chr/start/end."""
    # Accept either 'chr1:100-200' or 'chr1_100_200' style
    s = peaks.str.replace(":", "_", regex=False).str.replace("-", "_", regex=False)
    parts = s.str.split("_", n=2, expand=True)
    out = pd.DataFrame({
        "chr": parts[0],
        "start": pd.to_numeric(parts[1], errors="coerce"),
        "end":   pd.to_numeric(parts[2], errors="coerce"),
    })
    return out


def build_p2g_pairs(snps, level, group):
    """
    Load ./data/p2g/{level}/{group}.csv and build SNP-gene pairs
    for SNPs falling inside a linked peak. Vectorised overlap join.
    """
    p2g_dir = p2g_path(level)
    if not p2g_dir:
        return pd.DataFrame(columns=["snp_id", "gene", "source"])
    p2g_file = os.path.join(p2g_dir, f"{group}.csv")
    if not os.path.exists(p2g_file):
        return pd.DataFrame(columns=["snp_id", "gene", "source"])

    p2g = pd.read_csv(p2g_file)
    coords = parse_peak_coords(p2g["peak"])
    p2g = pd.concat([p2g.reset_index(drop=True), coords], axis=1).dropna(subset=["start", "end"])
    p2g["start"] = p2g["start"].astype(int)
    p2g["end"] = p2g["end"].astype(int)

    # Merge on chr then filter by pos in [start, end]
    j = snps[["snp_id", "chr", "pos"]].merge(p2g[["chr", "start", "end", "gene"]], on="chr")
    # Peaks are BED-format (0-based half-open): start is 0-based,
    # end is exclusive.  SNP pos is 1-based, so the overlap condition
    # is  start < pos <= end  (i.e. 0-based start < 1-based pos).
    j = j[(j["start"] < j["pos"]) & (j["pos"] <= j["end"])]
    j = j[["snp_id", "gene"]].drop_duplicates()
    j["source"] = "p2g"
    return j.reset_index(drop=True)


def combine_pairs(prox_pairs, p2g_pairs):
    """Merge proximity + p2g pairs; tag overlap as 'both'."""
    if len(prox_pairs) == 0 and len(p2g_pairs) == 0:
        return pd.DataFrame(columns=["snp_id", "gene", "source"])
    all_pairs = pd.concat(
        [prox_pairs[["snp_id", "gene", "source"]], p2g_pairs[["snp_id", "gene", "source"]]],
        ignore_index=True,
    )
    # For each (snp, gene), if both sources present → "both"
    src = (all_pairs.groupby(["snp_id", "gene"])["source"]
                    .apply(lambda x: "both" if set(x) == {"proximity", "p2g"} else x.iloc[0])
                    .reset_index())
    return src


# ─── Vectorised linear regression with optional covariates ───────────────────

def batch_linregress(x_mat, y_mat, covar_mat, min_donors, min_geno, min_per_geno):
    """
    Vectorised linear regression with optional covariates via Frisch-Waugh-Lovell.

    x_mat     : (n_tests, n_donors) — genotype per donor per test. NaN = missing.
    y_mat     : (n_tests, n_donors) — log-CPM per donor per test. NaN = missing.
    covar_mat : (n_donors, n_covars) — donor covariates (same for all tests), or None.

    When covariates are provided, tests are grouped by their valid-donor mask.
    For each mask group, a single projection matrix residualises both y and x
    on [intercept + covariates]. Simple regression on the residuals gives the
    correct genotype coefficient, SE, and p-value (FWL theorem).

    When covar_mat is None, falls back to a fully vectorised simple regression
    (no grouping needed).
    """
    n_tests, n_donors = x_mat.shape
    valid = ~(np.isnan(x_mat) | np.isnan(y_mat))

    # Per-test filters
    n_valid = valid.sum(axis=1)
    x_int = np.where(valid, x_mat, -1).astype(np.int8)
    n0 = ((x_int == 0) & valid).sum(axis=1)
    n1 = ((x_int == 1) & valid).sum(axis=1)
    n2 = ((x_int == 2) & valid).sum(axis=1)
    ge_per = ((n0 >= min_per_geno).astype(int) +
              (n1 >= min_per_geno).astype(int) +
              (n2 >= min_per_geno).astype(int))

    n_covars = covar_mat.shape[1] if covar_mat is not None else 0
    # Need enough df: n_valid > intercept + genotype + covariates
    min_n = max(min_donors, 2 + n_covars + 1)
    keep = (n_valid >= min_n) & (ge_per >= min_geno)

    slope = np.full(n_tests, np.nan)
    se    = np.full(n_tests, np.nan)
    r2    = np.full(n_tests, np.nan)
    pval  = np.full(n_tests, np.nan)

    if not keep.any():
        return pd.DataFrame({
            "n_donors": n_valid, "n_hom_ref": n0, "n_het": n1, "n_hom_alt": n2,
            "beta": slope, "se": se, "r_squared": r2,
            "linreg_pval": pval, "_pass": keep,
        })

    # ── No covariates: fully vectorised simple regression ────────────────
    if covar_mat is None:
        xv = np.where(valid, x_mat, 0.0)
        yv = np.where(valid, y_mat, 0.0)
        w  = valid.astype(np.float64)

        n   = w.sum(axis=1)
        sx  = (xv * w).sum(axis=1)
        sy  = (yv * w).sum(axis=1)
        sxx = (xv * xv * w).sum(axis=1)
        syy = (yv * yv * w).sum(axis=1)
        sxy = (xv * yv * w).sum(axis=1)

        with np.errstate(divide="ignore", invalid="ignore"):
            mean_x = sx / n
            mean_y = sy / n
            ss_xx  = sxx - n * mean_x ** 2
            ss_yy  = syy - n * mean_y ** 2
            ss_xy  = sxy - n * mean_x * mean_y

            b = ss_xy / ss_xx
            ss_res = ss_yy - b * ss_xy
            df = n - 2
            s2 = ss_res / df
            se_b = np.sqrt(s2 / ss_xx)
            r_val = ss_xy / np.sqrt(ss_xx * ss_yy)
            t_stat = b / se_b
            p_val = 2 * stats.t.sf(np.abs(t_stat), df=df)

        slope[keep] = b[keep]
        se[keep]    = se_b[keep]
        r2[keep]    = (r_val[keep]) ** 2
        pval[keep]  = np.clip(p_val[keep], 1e-16, 1.0)

        return pd.DataFrame({
            "n_donors": n_valid, "n_hom_ref": n0, "n_het": n1, "n_hom_alt": n2,
            "beta": slope, "se": se, "r_squared": r2,
            "linreg_pval": pval, "_pass": keep,
        })

    # ── With covariates: group by valid-donor mask, FWL residualise ──────
    keep_idx = np.where(keep)[0]
    # Group tests that share the same set of valid donors
    mask_groups = defaultdict(list)
    for i in keep_idx:
        key = valid[i].tobytes()
        mask_groups[key].append(i)

    p_full = 2 + n_covars  # intercept + genotype + covariates

    for mask_key, test_indices in mask_groups.items():
        test_indices = np.array(test_indices)
        donor_mask = np.frombuffer(mask_key, dtype=bool).copy()
        n_d = donor_mask.sum()
        df = n_d - p_full
        if df < 1:
            continue

        # Build covariate block for valid donors: [intercept, covariates]
        C = np.column_stack([np.ones(n_d), covar_mat[donor_mask]])
        try:
            CTC_inv = np.linalg.inv(C.T @ C)
        except np.linalg.LinAlgError:
            continue
        # Annihilator matrix: projects onto the space orthogonal to C
        M = np.eye(n_d) - C @ CTC_inv @ C.T

        # Extract valid-donor slices for this group of tests
        x_sub = x_mat[np.ix_(test_indices, donor_mask)]   # (n_sub, n_d)
        y_sub = y_mat[np.ix_(test_indices, donor_mask)]

        # Residualise x and y on covariates (M is symmetric)
        x_resid = x_sub @ M    # (n_sub, n_d)
        y_resid = y_sub @ M

        # Simple regression on residuals
        ss_xx = (x_resid * x_resid).sum(axis=1)
        ss_xy = (x_resid * y_resid).sum(axis=1)
        ss_yy = (y_resid * y_resid).sum(axis=1)

        with np.errstate(divide="ignore", invalid="ignore"):
            b = ss_xy / ss_xx
            # Full-model residuals
            u = y_resid - b[:, None] * x_resid
            ss_res = (u * u).sum(axis=1)
            s2 = ss_res / df
            se_b = np.sqrt(s2 / ss_xx)
            t_stat = b / se_b
            p_val = 2 * stats.t.sf(np.abs(t_stat), df=df)
            r_partial = ss_xy / np.sqrt(ss_xx * ss_yy)

        slope[test_indices] = b
        se[test_indices]    = se_b
        r2[test_indices]    = r_partial ** 2
        pval[test_indices]  = np.clip(p_val, 1e-16, 1.0)

    return pd.DataFrame({
        "n_donors": n_valid, "n_hom_ref": n0, "n_het": n1, "n_hom_alt": n2,
        "beta": slope, "se": se, "r_squared": r2,
        "linreg_pval": pval, "_pass": keep,
    })


# ─── Per-group worker ────────────────────────────────────────────────────────

def process_group(level, group, group_donors_ordered, donor_cell_idx,
                  gene_indices_needed, gene_index_to_name,
                  geno_lookup, test_pairs,
                  donor_covariates, covar_names,
                  min_geno, min_per_geno, min_cells, min_mean_count,
                  expr_path, expr_key):
    """
    Run eQTL tests for a single (level, group). Self-contained so it can
    be dispatched to a joblib worker.

    Loads the expression matrix backed (cheap per worker) and reads only
    the cell-slice for this group's donors.
    """
    # Suppress warnings in this worker process — joblib spawns fresh
    # Python interpreters that don't inherit the module-level filter.
    import warnings
    warnings.filterwarnings("ignore")

    t0 = time.time()

    # ── Load expression matrix (backed) and read just the cells we need ──
    import scanpy as sc
    if expr_key:
        import mudata as md
        mdata = md.read_h5mu(expr_path, backed="r")
        adata = mdata[expr_key]
    else:
        adata = sc.read_h5ad(expr_path, backed="r")

    # Collect all cell indices for this group (ordered by donor)
    all_cells = []
    donor_cell_slices = {}
    cursor = 0
    for d in group_donors_ordered:
        cells = donor_cell_idx[d]
        donor_cell_slices[d] = (cursor, cursor + len(cells))
        all_cells.extend(cells)
        cursor += len(cells)
    all_cells = np.asarray(all_cells, dtype=np.int64)

    # Read slice (works for backed CSR anndata). Force to sparse CSR.
    X_group = adata.X[all_cells, :]
    if not sps.issparse(X_group):
        X_group = sps.csr_matrix(X_group)
    else:
        X_group = X_group.tocsr()

    # ── Build donor × gene aggregation via matrix multiply ──────────────────
    n_donors_grp = len(group_donors_ordered)
    n_cells_grp = len(all_cells)
    rows, cols = [], []
    for di, d in enumerate(group_donors_ordered):
        lo, hi = donor_cell_slices[d]
        rows.extend([di] * (hi - lo))
        cols.extend(range(lo, hi))
    G = sps.csr_matrix(
        (np.ones(len(rows), dtype=np.float32), (rows, cols)),
        shape=(n_donors_grp, n_cells_grp),
    )

    # donor_gene : (n_donors_grp, n_genes)  — one sparse matmul
    donor_gene = (G @ X_group).toarray().astype(np.float64)
    lib_sizes = donor_gene.sum(axis=1)   # (n_donors_grp,)

    # ── Build covariate matrix for this group's donors ──────────────────────
    covar_mat = None
    if donor_covariates is not None:
        covar_cols = []
        for d in group_donors_ordered:
            if d in donor_covariates:
                covar_cols.append(donor_covariates[d])
            else:
                covar_cols.append(np.full(len(covar_names), np.nan))
        covar_mat = np.vstack(covar_cols)   # (n_donors_grp, n_covars)
        # Donors missing covariate info → exclude by zeroing lib_sizes
        bad_covar = np.any(np.isnan(covar_mat), axis=1)
        if bad_covar.any():
            lib_sizes[bad_covar] = 0

    # Filter tested pairs to genes we actually have
    mask_known_gene = test_pairs["gene"].isin(gene_index_to_name.values())
    test_pairs = test_pairs.loc[mask_known_gene].reset_index(drop=True)
    if len(test_pairs) == 0:
        return [], time.time() - t0, n_donors_grp, 0, 0

    # Map gene name → column in donor_gene (= position in gene_indices_needed)
    gene_to_col = {gene_index_to_name[gi]: ci
                   for ci, gi in enumerate(gene_indices_needed)}
    gene_col = np.array([gene_to_col[g] for g in test_pairs["gene"].values])

    # ── Build x_mat (genotypes) and raw counts for all pairs ────────────────
    donor_to_idx = {d: i for i, d in enumerate(group_donors_ordered)}
    n_tests = len(test_pairs)

    # Raw gene counts per (pair, donor)
    gene_counts = donor_gene[:, gene_col].T   # (n_tests, n_donors_grp)

    # Genotype per (pair, donor)
    x_mat = np.full((n_tests, n_donors_grp), np.nan)
    snp_ids = test_pairs["snp_id"].values
    for ti, snp_id in enumerate(snp_ids):
        gdict = geno_lookup.get(snp_id, {})
        for d, gt in gdict.items():
            j = donor_to_idx.get(d)
            if j is None:
                continue
            if not (isinstance(gt, float) and np.isnan(gt)):
                try:
                    x_mat[ti, j] = float(gt)
                except (TypeError, ValueError):
                    pass

    # ── Per-test quality filtering ──────────────────────────────────────────
    # 1. Mask out donors with too few cells
    n_cells = np.array([len(donor_cell_idx[d]) for d in group_donors_ordered])
    cell_ok = n_cells >= min_cells                    # (n_donors_grp,)
    x_mat[:, ~cell_ok] = np.nan

    # 2. Genotype representation: ≥ min_geno classes, each with ≥ min_per_geno donors
    eligible = ~np.isnan(x_mat) & (lib_sizes[None, :] > 0)
    x_int = np.where(eligible, x_mat, -1).astype(np.int8)
    n0 = ((x_int == 0) & eligible).sum(axis=1)
    n1 = ((x_int == 1) & eligible).sum(axis=1)
    n2 = ((x_int == 2) & eligible).sum(axis=1)
    ge_per = (((n0 >= min_per_geno).astype(int)) +
              ((n1 >= min_per_geno).astype(int)) +
              ((n2 >= min_per_geno).astype(int)))
    pass_geno = ge_per >= min_geno

    # 3. Expression filter: max mean raw count across genotype classes ≥ threshold
    mask0 = (x_int == 0) & eligible
    mask1 = (x_int == 1) & eligible
    mask2 = (x_int == 2) & eligible
    cnt0, cnt1, cnt2 = mask0.sum(axis=1), mask1.sum(axis=1), mask2.sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        mean0 = np.where(cnt0 > 0, (gene_counts * mask0).sum(axis=1) / cnt0, 0)
        mean1 = np.where(cnt1 > 0, (gene_counts * mask1).sum(axis=1) / cnt1, 0)
        mean2 = np.where(cnt2 > 0, (gene_counts * mask2).sum(axis=1) / cnt2, 0)
    max_mean = np.maximum(mean0, np.maximum(mean1, mean2))
    pass_expr = max_mean >= min_mean_count

    # Combined filter
    pass_filter = pass_geno & pass_expr
    keep_idx = np.where(pass_filter)[0]

    if len(keep_idx) == 0:
        return [], time.time() - t0, n_donors_grp, 0, n_tests

    # Subset to passing tests
    test_pairs_filt = test_pairs.iloc[keep_idx].reset_index(drop=True)
    x_filt = x_mat[keep_idx]
    gene_counts_filt = gene_counts[keep_idx]

    # ── Log-CPM (only for passing tests) ────────────────────────────────────
    with np.errstate(divide="ignore", invalid="ignore"):
        log_cpm = np.where(
            (lib_sizes[None, :] > 0),
            np.log1p(1e6 * gene_counts_filt / np.where(lib_sizes[None, :] > 0, lib_sizes[None, :], 1)),
            np.nan,
        )

    # ── Batched regression ──────────────────────────────────────────────────
    n_covars = covar_mat.shape[1] if covar_mat is not None else 0
    min_d_reg = 2 + n_covars + 1  # minimum donors for valid regression
    reg = batch_linregress(x_filt, log_cpm, covar_mat, min_d_reg, min_geno, min_per_geno)

    # Assemble results rows (only passing tests with valid p-values)
    out_rows = []
    pass_reg = reg["_pass"].values & ~np.isnan(reg["linreg_pval"].values)
    for i in np.where(pass_reg)[0]:
        row = {
            "snp_id": test_pairs_filt.iloc[i]["snp_id"],
            "gene":   test_pairs_filt.iloc[i]["gene"],
            "source": test_pairs_filt.iloc[i]["source"],
            "n_donors": int(reg.iloc[i]["n_donors"]),
            "n_hom_ref": int(reg.iloc[i]["n_hom_ref"]),
            "n_het":     int(reg.iloc[i]["n_het"]),
            "n_hom_alt": int(reg.iloc[i]["n_hom_alt"]),
            "beta": float(reg.iloc[i]["beta"]),
            "se":   float(reg.iloc[i]["se"]),
            "r_squared": float(reg.iloc[i]["r_squared"]),
            "linreg_pval": float(reg.iloc[i]["linreg_pval"]),
        }
        row["group"] = group
        out_rows.append(row)

    n_tested = len(out_rows)
    n_skipped = n_tests - n_tested
    elapsed = time.time() - t0
    return out_rows, elapsed, n_donors_grp, n_tested, n_skipped


# ─── Main ────────────────────────────────────────────────────────────────────

def main():
    print_header("100: eQTL Mapping")

    snps = pd.read_csv(os.path.join(results_path("genotype"), "snp_master.tsv"), sep="\t")
    geno_df = pd.read_csv(os.path.join(results_path("genotype"), "genotype_matrix.tsv"), sep="\t")
    metadata, donors, levels = load_metadata()
    donor_cols = [c for c in geno_df.columns if c in donors]
    geno_lookup = {r["snp_id"]: {d: r[d] for d in donor_cols}
                   for _, r in geno_df.iterrows()}

    # ── Build SNP annotation lookup ────────────────────────────────────────
    snp_annot = snps[["snp_id"]].copy()
    snp_annot["snp_id_full"] = (snps["chr"] + ":" +
                                 snps["pos"].astype(str) + ":" +
                                 snps["ref"].fillna("") + "_" +
                                 snps["alt"].fillna(""))
    for col in ["pip", "trait", "efo_id", "gnomad_af", "maf"]:
        if col in snps.columns:
            snp_annot[col] = snps[col]

    # ── Load donor covariates ───────────────────────────────────────────────
    donor_meta = load_donors()
    donor_covariates, covar_names = build_donor_covariates(donor_meta)

    # ── Load expression matrix ONCE to build barcode/gene maps ──────────────
    print("Opening expression matrix (backed) for barcode/gene maps...")
    t0 = time.time()
    rna = load_matrix(CFG["EXPRESSION_PATH"], CFG["EXPRESSION_KEY"], in_memory=False)
    print(f"  {rna.shape[0]} cells × {rna.shape[1]} genes "
          f"(opened in {time.time() - t0:.1f}s)")

    if "gene_name" in rna.var.columns:
        gene_names = rna.var["gene_name"].tolist()
    else:
        gene_names = list(rna.var.index)
    sym_to_idx = {g: i for i, g in enumerate(gene_names)}

    # ── Barcode → (donor, level-group) from cells.csv only ──────────────────
    barcode_map = build_barcode_map(metadata)
    rna_barcodes = list(rna.obs.index)
    bc_set = set(barcode_map.index)
    matched = [b for b in rna_barcodes if b in bc_set]
    print(f"  RNA barcodes: {len(rna_barcodes):,}")
    print(f"  cells.csv barcodes: {len(bc_set):,}")
    print(f"  Overlap: {len(matched):,}")

    bc_to_pos = {b: i for i, b in enumerate(rna_barcodes)}
    cell_donor = np.full(len(rna_barcodes), "", dtype=object)
    level_cols = [c for c in metadata.columns if c not in ("barcode", "donor")]
    cell_levels = {col: np.full(len(rna_barcodes), "", dtype=object) for col in level_cols}

    for bc in matched:
        idx = bc_to_pos[bc]
        row = barcode_map.loc[bc]
        cell_donor[idx] = row["donor"]
        for col in level_cols:
            cell_levels[col][idx] = str(row[col]) if pd.notna(row[col]) else ""

    # Close the backed handle — workers will re-open it themselves
    try:
        rna.file.close()
    except Exception:
        pass
    del rna

    # ── Gene coords + proximity pairs (compute ONCE) ────────────────────────
    print("Loading gene coordinates...")
    gene_coords = load_gene_coords(CFG["GTF_PATH"])
    print(f"  {len(gene_coords)} genes in GTF")

    print("Building proximity pairs (once, vectorised)...")
    t0 = time.time()
    prox_pairs_all = build_proximity_pairs(snps, gene_coords, CFG["QTL_PROXIMITY_WINDOW"])
    print(f"  {len(prox_pairs_all):,} proximity pairs ({time.time() - t0:.1f}s)")

    # ── Worker count ────────────────────────────────────────────────────────
    n_workers = int(CFG.get("N_WORKERS", 16))

    # ── Loop levels; parallelise over groups within each level ──────────────
    expr_path = CFG["EXPRESSION_PATH"]
    expr_key = CFG["EXPRESSION_KEY"]

    for level in levels:
        OUT = results_path("eqtl", level)
        groups = get_level_groups(metadata, level)
        min_d = CFG["QTL_MIN_DONORS"]

        print(f"\n=== {level} ({len(groups)} groups) ===")

        # Prepare per-group inputs upfront (so workers get pure data)
        jobs = []
        all_test_pairs = []

        for group in groups:
            # Pairs: proximity (cached) + p2g (per group) → combine
            p2g_pairs = build_p2g_pairs(snps, level, group)
            test_pairs = combine_pairs(prox_pairs_all, p2g_pairs)
            if len(test_pairs) == 0:
                continue

            # Restrict to genes present in expression matrix
            test_pairs = test_pairs[test_pairs["gene"].isin(sym_to_idx)].reset_index(drop=True)
            if len(test_pairs) == 0:
                continue

            # Save the test-pair list for this group
            tp_save = test_pairs.copy()
            if level != "bulk":
                tp_save["group"] = group
            all_test_pairs.append(tp_save)

            # Cell mask & donor → cell indices for this group
            if level == "bulk":
                group_mask = cell_donor != ""
            else:
                group_mask = cell_levels[level] == group

            donor_cell_idx = {}
            for i in np.where(group_mask)[0]:
                d = cell_donor[i]
                if d == "":
                    continue
                donor_cell_idx.setdefault(d, []).append(int(i))

            if len(donor_cell_idx) < min_d:
                if level != "bulk":
                    print(f"    {group}: {len(donor_cell_idx)} donors (< {min_d}), skipping")
                continue

            # Genes we actually need for this group's tests
            genes_needed = sorted(set(test_pairs["gene"]))
            gene_indices_needed = [sym_to_idx[g] for g in genes_needed]
            gene_index_to_name = {sym_to_idx[g]: g for g in genes_needed}

            group_donors_ordered = sorted(donor_cell_idx.keys())

            jobs.append({
                "group": group,
                "group_donors_ordered": group_donors_ordered,
                "donor_cell_idx": donor_cell_idx,
                "gene_indices_needed": gene_indices_needed,
                "gene_index_to_name": gene_index_to_name,
                "test_pairs": test_pairs,
            })

        if not jobs:
            pd.DataFrame().to_csv(os.path.join(OUT, "eQTL_results.tsv"),
                                   sep="\t", index=False)
            pd.DataFrame(columns=["snp_id", "gene", "source"]).to_csv(
                os.path.join(OUT, "test_pairs.tsv"), sep="\t", index=False)
            continue

        # Dispatch jobs in parallel (one worker per group, capped at n_workers)
        n_jobs = min(len(jobs), n_workers)
        print(f"  Dispatching {len(jobs)} groups across {n_jobs} workers...")

        results_by_group = Parallel(n_jobs=n_jobs, backend="loky", verbose=0)(
            delayed(process_group)(
                level, j["group"], j["group_donors_ordered"], j["donor_cell_idx"],
                j["gene_indices_needed"], j["gene_index_to_name"],
                geno_lookup, j["test_pairs"],
                donor_covariates, covar_names,
                CFG["QTL_MIN_GENOTYPES"], CFG["QTL_MIN_DONORS_PER_GENOTYPE"],
                CFG["QTL_MIN_CELLS_PER_DATUM"], CFG["QTL_MIN_MEAN_GENE_COUNT"],
                expr_path, expr_key,
            )
            for j in jobs
        )

        all_results = []
        for j, (rows, elapsed, n_d, n_tested, n_skipped) in zip(jobs, results_by_group):
            all_results.extend(rows)
            tag = f"{j['group']}: " if level != "bulk" else ""
            print(f"  {tag}{n_d} donors, {n_tested} tested, "
                  f"{n_skipped} skipped ({elapsed:.1f}s)")

        # ── FDR + save ──────────────────────────────────────────────────────
        df = pd.DataFrame(all_results)
        if len(df) > 0:
            # NaN-safe FDR: exclude rows with NaN p-values to prevent
            # np.minimum.accumulate from poisoning the entire correction.
            df["linreg_fdr"] = np.nan
            if level == "bulk":
                valid_p = ~np.isnan(df["linreg_pval"])
                if valid_p.sum() > 0:
                    _, fdr_vals, _, _ = multipletests(
                        df.loc[valid_p, "linreg_pval"], method="fdr_bh")
                    df.loc[valid_p, "linreg_fdr"] = fdr_vals
            else:
                for g in df["group"].unique():
                    m = (df["group"] == g) & ~np.isnan(df["linreg_pval"])
                    if m.sum() > 0:
                        _, fdr_vals, _, _ = multipletests(
                            df.loc[m, "linreg_pval"], method="fdr_bh")
                        df.loc[m, "linreg_fdr"] = fdr_vals

            n_sig = (df["linreg_fdr"] < CFG["QTL_FDR_THRESH"]).sum()
            n_nan = df["linreg_fdr"].isna().sum()
            print(f"  Total: {len(df)} tested, {n_sig} FDR<{CFG['QTL_FDR_THRESH']}"
                  + (f", {n_nan} with NaN pval" if n_nan > 0 else ""))

            # Add SNP annotations and level
            df = df.merge(snp_annot, on="snp_id", how="left")
            df["level"] = level

        if all_test_pairs:
            tp_combined = pd.concat(all_test_pairs, ignore_index=True)
            tp_combined.to_csv(os.path.join(OUT, "test_pairs.tsv"),
                                sep="\t", index=False)
        else:
            pd.DataFrame(columns=["snp_id", "gene", "source"]).to_csv(
                os.path.join(OUT, "test_pairs.tsv"), sep="\t", index=False)

        df.to_csv(os.path.join(OUT, "eQTL_results.tsv"), sep="\t", index=False)

    print_done("100: eQTL", results_path("eqtl"))


if __name__ == "__main__":
    main()
