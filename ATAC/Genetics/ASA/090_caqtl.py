#!/usr/bin/env python3
"""090: Peak-level caQTL mapping at all analysis levels.

Revised for speed (mirrors the 100_eqtl.py refactor):
  1. SNP→peak mapping is vectorised (merge on chr + boolean filter),
     replacing an O(SNPs × peaks) pandas filter loop.
  2. Donor-level peak counts via a single sparse matmul per group
     (G @ X_group → n_donors × n_peaks), instead of per-SNP column slicing.
  3. Batched linear regression: all SNP-peak pairs for a group tested
     in one vectorised call instead of scipy.stats.linregress per pair.
  4. Group-level parallelism with joblib (each group is independent).
  5. Donor covariates (sex, age) via Frisch-Waugh-Lovell residualisation.

Notes:
  - The peak matrix is loaded into memory (only the ~655 peaks overlapping
    SNPs) before parallelisation, so workers don't need to re-open the
    HDF5 file — avoids concurrent-read I/O errors on network filesystems.
  - Output layout is unchanged:
        ./results/caqtl/snp_peak_mapping.tsv
        ./results/caqtl/{level}/caQTL_results.tsv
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

from pipeline_config import (CFG, load_snps, load_metadata, load_matrix,
                              load_donors, build_donor_covariates,
                              build_barcode_map, get_level_groups,
                              results_path, print_header, print_done)


# ─── SNP → peak mapping (vectorised) ─────────────────────────────────────────

def map_snps_to_peaks(snps, peak_var):
    """
    Map each SNP to its overlapping ATAC peak. Vectorised overlap join.

    If a SNP falls in multiple peaks, keeps the first (matches original behaviour).
    """
    s = pd.Series(peak_var.index).str.replace(":", "_", regex=False) \
                                  .str.replace("-", "_", regex=False)
    parts = s.str.split("_", n=2, expand=True)
    peak_df = pd.DataFrame({
        "peak_id": list(peak_var.index),
        "chr": parts[0].values,
        "start": pd.to_numeric(parts[1], errors="coerce").values,
        "end":   pd.to_numeric(parts[2], errors="coerce").values,
    }).dropna(subset=["start", "end"])
    peak_df["start"] = peak_df["start"].astype(int)
    peak_df["end"] = peak_df["end"].astype(int)

    j = snps[["snp_id", "chr", "pos"]].merge(peak_df, on="chr")
    # Peaks are BED-format (0-based half-open): start is 0-based,
    # end is exclusive.  SNP pos is 1-based, so the overlap condition
    # is  start < pos <= end  (i.e. 0-based start < 1-based pos).
    j = j[(j["start"] < j["pos"]) & (j["pos"] <= j["end"])]
    return (j.drop_duplicates("snp_id", keep="first")[["snp_id", "peak_id"]]
             .reset_index(drop=True))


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
                  peak_data, snp_peak_pairs,
                  geno_lookup,
                  donor_covariates, covar_names,
                  min_geno, min_per_geno, min_cells, min_mean_count):
    """
    Run caQTL tests for a single (level, group). Self-contained so it can
    be dispatched to a joblib worker.

    peak_data is an in-memory sparse matrix (n_cells, n_relevant_peaks),
    pre-sliced to only the peaks overlapping SNPs.
    """
    import warnings
    warnings.filterwarnings("ignore")

    t0 = time.time()

    # ── Slice cells for this group from in-memory peak_data ───────────────
    all_cells = []
    donor_cell_slices = {}
    cursor = 0
    for d in group_donors_ordered:
        cells = donor_cell_idx[d]
        donor_cell_slices[d] = (cursor, cursor + len(cells))
        all_cells.extend(cells)
        cursor += len(cells)
    all_cells = np.asarray(all_cells, dtype=np.int64)

    X_group = peak_data[all_cells, :]
    if not sps.issparse(X_group):
        X_group = sps.csr_matrix(X_group)
    else:
        X_group = X_group.tocsr()

    # ── Donor × peak aggregation via one sparse matmul ──────────────────────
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

    # donor_peak : (n_donors_grp, n_relevant_peaks) — dense after matmul
    donor_peak = (G @ X_group).toarray().astype(np.float64)
    lib_sizes = donor_peak.sum(axis=1)   # total ATAC counts per donor in this group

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
        bad_covar = np.any(np.isnan(covar_mat), axis=1)
        if bad_covar.any():
            lib_sizes[bad_covar] = 0

    # ── Build x_mat (genotypes) and raw counts for all SNP-peak pairs ───────
    n_tests = len(snp_peak_pairs)
    if n_tests == 0:
        return [], time.time() - t0, n_donors_grp, 0, 0

    # peak_col maps each test to a column in the (already subsetted) peak_data
    peak_col = snp_peak_pairs["_peak_col"].values
    donor_to_idx = {d: i for i, d in enumerate(group_donors_ordered)}

    # Raw peak counts per (pair, donor)
    peak_counts = donor_peak[:, peak_col].T   # (n_tests, n_donors_grp)

    # Genotype per (pair, donor)
    x_mat = np.full((n_tests, n_donors_grp), np.nan)
    snp_ids = snp_peak_pairs["snp_id"].values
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

    # 3. Accessibility filter: max mean raw count across genotype classes ≥ threshold
    mask0 = (x_int == 0) & eligible
    mask1 = (x_int == 1) & eligible
    mask2 = (x_int == 2) & eligible
    cnt0, cnt1, cnt2 = mask0.sum(axis=1), mask1.sum(axis=1), mask2.sum(axis=1)
    with np.errstate(divide="ignore", invalid="ignore"):
        mean0 = np.where(cnt0 > 0, (peak_counts * mask0).sum(axis=1) / cnt0, 0)
        mean1 = np.where(cnt1 > 0, (peak_counts * mask1).sum(axis=1) / cnt1, 0)
        mean2 = np.where(cnt2 > 0, (peak_counts * mask2).sum(axis=1) / cnt2, 0)
    max_mean = np.maximum(mean0, np.maximum(mean1, mean2))
    pass_expr = max_mean >= min_mean_count

    # Combined filter
    pass_filter = pass_geno & pass_expr
    keep_idx = np.where(pass_filter)[0]

    if len(keep_idx) == 0:
        return [], time.time() - t0, n_donors_grp, 0, n_tests

    # Subset to passing tests
    snp_peak_filt = snp_peak_pairs.iloc[keep_idx].reset_index(drop=True)
    x_filt = x_mat[keep_idx]
    peak_counts_filt = peak_counts[keep_idx]

    # ── Log-CPM (only for passing tests) ────────────────────────────────────
    with np.errstate(divide="ignore", invalid="ignore"):
        safe_lib = np.where(lib_sizes[None, :] > 0, lib_sizes[None, :], 1.0)
        log_cpm = np.where(
            lib_sizes[None, :] > 0,
            np.log1p(1e6 * peak_counts_filt / safe_lib),
            np.nan,
        )

    # ── Batched regression ──────────────────────────────────────────────────
    n_covars = covar_mat.shape[1] if covar_mat is not None else 0
    min_d_reg = 2 + n_covars + 1
    reg = batch_linregress(x_filt, log_cpm, covar_mat, min_d_reg, min_geno, min_per_geno)

    out_rows = []
    pass_reg = reg["_pass"].values & ~np.isnan(reg["linreg_pval"].values)
    for i in np.where(pass_reg)[0]:
        row = {
            "snp_id":  snp_peak_filt.iloc[i]["snp_id"],
            "peak_id": snp_peak_filt.iloc[i]["peak_id"],
            "n_donors":  int(reg.iloc[i]["n_donors"]),
            "n_hom_ref": int(reg.iloc[i]["n_hom_ref"]),
            "n_het":     int(reg.iloc[i]["n_het"]),
            "n_hom_alt": int(reg.iloc[i]["n_hom_alt"]),
            "beta": float(reg.iloc[i]["beta"]),
            "se":   float(reg.iloc[i]["se"]),
            "r_squared":   float(reg.iloc[i]["r_squared"]),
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
    print_header("090: caQTL (Peak-Level)")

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

    # ── Open peak matrix to build barcode/peak maps ─────────────────────────
    print("Opening peak matrix for barcode/peak maps...")
    t0 = time.time()
    atac = load_matrix(CFG["PEAKS_PATH"], CFG["PEAKS_KEY"], in_memory=False)
    print(f"  {atac.shape[0]} cells × {atac.shape[1]} peaks "
          f"(opened in {time.time() - t0:.1f}s)")

    # ── SNP → peak mapping (vectorised, once) ───────────────────────────────
    print("Building SNP-peak mapping (vectorised)...")
    t0 = time.time()
    snp_peak = map_snps_to_peaks(snps, atac.var)
    peak_to_idx = {p: i for i, p in enumerate(atac.var.index)}
    snp_peak["peak_idx"] = snp_peak["peak_id"].map(peak_to_idx)
    snp_peak = snp_peak.dropna(subset=["peak_idx"]).reset_index(drop=True)
    snp_peak["peak_idx"] = snp_peak["peak_idx"].astype(int)
    print(f"  SNPs in peaks: {len(snp_peak)}/{len(snps)} ({time.time() - t0:.1f}s)")

    # Save SNP-peak mapping once (at ./results/caqtl/snp_peak_mapping.tsv)
    snp_peak[["snp_id", "peak_id", "peak_idx"]].to_csv(
        os.path.join(results_path("caqtl"), "snp_peak_mapping.tsv"),
        sep="\t", index=False,
    )

    # ── Load only the relevant peaks into memory ────────────────────────────
    peak_indices_needed = sorted(set(snp_peak["peak_idx"].tolist()))
    print(f"Loading {len(peak_indices_needed)} peaks into memory...")
    t0 = time.time()
    peak_data = atac.X[:, peak_indices_needed]
    if not sps.issparse(peak_data):
        peak_data = sps.csc_matrix(peak_data)
    else:
        peak_data = peak_data.tocsc()
    print(f"  Loaded: {peak_data.shape} ({time.time() - t0:.1f}s)")

    # Build column mapping: original peak_idx → column in peak_data
    orig_idx_to_sub_col = {pi: ci for ci, pi in enumerate(peak_indices_needed)}
    snp_peak_pairs_df = snp_peak[["snp_id", "peak_id"]].copy()
    snp_peak_pairs_df["_peak_col"] = snp_peak["peak_idx"].map(orig_idx_to_sub_col).astype(int)

    # ── Build barcode → metadata mapping from cells.csv only ────────────────
    barcode_map = build_barcode_map(metadata)
    atac_barcodes = list(atac.obs.index)
    bc_set = set(barcode_map.index)
    matched = [b for b in atac_barcodes if b in bc_set]
    print(f"  ATAC barcodes: {len(atac_barcodes):,}")
    print(f"  cells.csv barcodes: {len(bc_set):,}")
    print(f"  Overlap: {len(matched):,}")

    bc_to_pos = {b: i for i, b in enumerate(atac_barcodes)}
    cell_donor = np.full(len(atac_barcodes), "", dtype=object)
    level_cols = [c for c in metadata.columns if c not in ("barcode", "donor")]
    cell_levels = {col: np.full(len(atac_barcodes), "", dtype=object) for col in level_cols}

    for bc in matched:
        idx = bc_to_pos[bc]
        row = barcode_map.loc[bc]
        cell_donor[idx] = row["donor"]
        for col in level_cols:
            cell_levels[col][idx] = str(row[col]) if pd.notna(row[col]) else ""

    # Close the backed handle — data is already in memory
    try:
        atac.file.close()
    except Exception:
        pass
    del atac

    # ── Loop levels, parallelise over groups ────────────────────────────────
    n_workers = int(CFG.get("N_WORKERS", 16))

    for level in levels:
        OUT = results_path("caqtl", level)
        groups = get_level_groups(metadata, level)
        min_d = CFG["QTL_MIN_DONORS"]

        print(f"\n=== {level} ({len(groups)} groups) ===")

        jobs = []
        for group in groups:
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

            group_donors_ordered = sorted(donor_cell_idx.keys())
            jobs.append({
                "group": group,
                "group_donors_ordered": group_donors_ordered,
                "donor_cell_idx": donor_cell_idx,
            })

        if not jobs:
            pd.DataFrame().to_csv(os.path.join(OUT, "caQTL_results.tsv"),
                                   sep="\t", index=False)
            continue

        n_jobs = min(len(jobs), n_workers)
        print(f"  Dispatching {len(jobs)} groups across {n_jobs} workers...")

        results_by_group = Parallel(n_jobs=n_jobs, backend="loky", verbose=0)(
            delayed(process_group)(
                level, j["group"], j["group_donors_ordered"], j["donor_cell_idx"],
                peak_data, snp_peak_pairs_df,
                geno_lookup,
                donor_covariates, covar_names,
                CFG["QTL_MIN_GENOTYPES"], CFG["QTL_MIN_DONORS_PER_GENOTYPE"],
                CFG["QTL_MIN_CELLS_PER_DATUM"], CFG["QTL_MIN_MEAN_FRAG_COUNT"],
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

        df.to_csv(os.path.join(OUT, "caQTL_results.tsv"), sep="\t", index=False)

    print_done("090: caQTL", results_path("caqtl"))


if __name__ == "__main__":
    main()
