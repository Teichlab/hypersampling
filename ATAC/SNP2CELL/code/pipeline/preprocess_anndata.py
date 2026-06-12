#!/usr/bin/env python
"""preprocess_anndata.py

"""
from __future__ import annotations

import logging
import os
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
log = logging.getLogger(__name__)

# INPUT is an external object (global Multiome h5ad, not shipped in the bundle);
# set SNP2CELL_GLOBAL_H5AD to your local copy. OUT_DIR defaults bundle-relative.
INPUT = Path(os.environ.get(
    "SNP2CELL_GLOBAL_H5AD",
    "/path/to/data/projects/hypersampling/data/GEX/"
    "objects/hypersampling_cell_state_annotated_12Nov2024___global_Multiome_only.h5ad",
))
OUT_DIR = Path(os.environ.get(
    "SNP2CELL_INPUTS_DIR", str(Path(__file__).resolve().parents[2] / "inputs")
))
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT = OUT_DIR / "heart_multiome_global_for_s2c.h5ad"
OUT_VAR_LOG = OUT_DIR / "heart_multiome_global_for_s2c_var_resolution.tsv"

CHUNK = 50_000


def main() -> None:
    log.info("Opening backed AnnData: %s", INPUT)
    a = ad.read_h5ad(INPUT, backed="r")
    n_obs, n_var = a.shape
    log.info("  shape=%s, var has gene_name col=%s", a.shape, "gene_name" in a.var.columns)
    if "gene_name" not in a.var.columns:
        log.error("var.gene_name not found")
        sys.exit(1)

    # ---- 1) gene-wise total raw counts via chunked sum
    log.info("Computing gene-wise total raw counts in chunks of %d ...", CHUNK)
    gene_total = np.zeros(n_var, dtype=np.float64)
    for i in range(0, n_obs, CHUNK):
        j = min(i + CHUNK, n_obs)
        sub = a.X[i:j]
        if sp.issparse(sub):
            gene_total += np.asarray(sub.sum(axis=0)).flatten()
        else:
            gene_total += np.asarray(sub).sum(axis=0)
        if (i // CHUNK) % 4 == 0:
            log.info("  rows %d / %d done (cum sum=%.2e)", j, n_obs, gene_total.sum())
    log.info("Total UMI sum: %.3e", gene_total.sum())

    # ---- 2) resolve duplicate gene_name with keep_max_expr
    log.info("Resolving duplicate gene_name (keep_max_expr) ...")
    var = a.var[["gene_name"]].copy()
    var["_total"] = gene_total
    var["_idx_orig"] = np.arange(n_var)

    # drop NaN/empty gene_name
    var["gene_name"] = var["gene_name"].astype(str).replace({"nan": np.nan})
    n_before = len(var)
    var = var[var["gene_name"].notna() & (var["gene_name"] != "")]
    log.info("  dropped %d rows with NaN/empty gene_name", n_before - len(var))

    # keep first occurrence after sorting by _total desc
    var_sorted = var.sort_values("_total", ascending=False)
    chosen = var_sorted.drop_duplicates(subset="gene_name", keep="first")
    chosen = chosen.sort_values("_idx_orig")  # restore var ordering
    keep_idx = chosen["_idx_orig"].to_numpy()
    log.info(
        "  unique gene_name kept: %d (out of %d ENSGs); duplicates dropped: %d",
        len(chosen), n_var, n_var - len(chosen),
    )

    # log var resolution (which ENSGs were kept vs dropped per gene_name)
    resolved = (
        var.assign(kept=var["_idx_orig"].isin(keep_idx))
           .reset_index()
           .rename(columns={"index": "gene_id"})
    )
    resolved.to_csv(OUT_VAR_LOG, sep="\t", index=False)
    log.info("var resolution log -> %s", OUT_VAR_LOG)

    # ---- 3) subset to memory
    log.info("Loading subset to memory: %d cells x %d genes ...", n_obs, len(keep_idx))
    a_sub = a[:, keep_idx].to_memory()
    log.info(
        "  loaded. X type=%s, dtype=%s, sparse=%s",
        type(a_sub.X).__name__, a_sub.X.dtype, sp.issparse(a_sub.X),
    )

    # ---- 4) rename var.index to gene_name
    log.info("Renaming var.index = gene_name (HGNC symbol) ...")
    a_sub.var["gene_id"] = a_sub.var.index
    a_sub.var_names = a_sub.var["gene_name"].astype(str).values
    a_sub.var_names_make_unique()
    log.info("  var index sample: %s", list(a_sub.var_names[:5]))

    # ---- 5) save raw counts to layer + normalize + log1p
    log.info("Storing raw counts to layers['counts'] ...")
    a_sub.layers["counts"] = a_sub.X.copy()

    log.info("normalize_total(target_sum=1e4) ...")
    sc.pp.normalize_total(a_sub, target_sum=1e4)
    log.info("log1p ...")
    sc.pp.log1p(a_sub)

    # X stats sanity
    if sp.issparse(a_sub.X):
        sample = a_sub.X[:200].toarray()
    else:
        sample = np.asarray(a_sub.X[:200])
    log.info("  X[:200] min/max after log1p: %.3f / %.3f", sample.min(), sample.max())

    # ---- 6) write
    log.info("Writing -> %s ...", OUT)
    a_sub.write_h5ad(OUT, compression="gzip")
    log.info("  written: %.2f GB", OUT.stat().st_size / 1e9)
    log.info("DONE")


if __name__ == "__main__":
    main()
