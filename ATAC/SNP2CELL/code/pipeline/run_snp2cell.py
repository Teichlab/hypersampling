#!/usr/bin/env python
"""run_snp2cell.py

End-to-end SNP2CELL run for cardiac fine-mapped credible set + DE overlap.

Per-EFO mode (one EFO category per job, max + sum aggregation):
  Usage:
    python run_snp2cell.py --efo EFO_0000275   # AF
    python run_snp2cell.py --efo EFO_0001645   # CAD
    python run_snp2cell.py --efo EFO_0000266   # AVS

Each invocation:
  1) Load heart_egrn_v1.pkl -> SNP2CELL object
  2) Build 2 score_dcts for the chosen EFO (max + sum); add_score x 2
  3) Load AnnData; adata_add_de_scores (groupby=cell_type_12Nov2024) once
  4) adata_combine_de_scores x 2 (overlap with cell-type DE)
  5) Save s2c pkl + scores TSV + figures (per-EFO files)

"""
from __future__ import annotations

import argparse
import bisect
import gc
import json
import logging
import os
import pickle
import random
import re
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use("Agg")  # headless / cluster
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import snp2cell

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
log = logging.getLogger(__name__)

# ---- paths ----
# Defaults are bundle-relative (submission/ = parents[2]); override any of these
# with the matching env var to reproduce the original CSD3 as-ran layout.
ROOT = Path(os.environ.get("SNP2CELL_ROOT", str(Path(__file__).resolve().parents[2])))
EGRN_PKL = Path(os.environ.get("SNP2CELL_EGRN_PKL", ROOT / "grns" / "heart_egrn_v1.pkl"))
# Fine-mapped GWAS credible set (655 SNP across 3 EFO; PIP>=0.4). Verified identical
# to the as-ran internal scGenetics_v3 snps.csv by per-EFO md5(chr,pos,ref,alt,pip).
SNP_CSV = Path(os.environ.get("SNP2CELL_SNP_CSV", ROOT / "inputs" / "user_snps.csv"))
ADATA_PATH = Path(os.environ.get(
    "SNP2CELL_ADATA", ROOT / "inputs" / "heart_multiome_global_for_s2c.h5ad"
))

# ---- params ----
NCPU = 32
NUM_RAND = 1000
GROUPBY = "cell_type_12Nov2024"     # 18 broad cell types in adata.obs
SUFFIX = "__zscore_mad"              # tutorial default suffix
SEED = 20260504
EFO_LABELS = {
    "EFO_0000275": "Atrial fibrillation",
    "EFO_0001645": "Coronary artery disease",
    "EFO_0000266": "Aortic valve stenosis",
}

REGION_RE = re.compile(r"^(chr[\dXYM]+):(\d+)-(\d+)$")


# ---- helpers ----------------------------------------------------------------
def index_region_nodes(G):
    """Build per-chr sorted list of (start, end, name); raise on overlap."""
    by_chr: dict[str, list[tuple[int, int, str]]] = defaultdict(list)
    for n in G.nodes:
        if not isinstance(n, str):
            continue
        m = REGION_RE.match(n)
        if m:
            c, s, e = m.group(1), int(m.group(2)), int(m.group(3))
            by_chr[c].append((s, e, n))
    for c in by_chr:
        by_chr[c].sort(key=lambda x: x[0])
        prev_e = -1
        prev_n = None
        for s, e, n in by_chr[c]:
            if s < prev_e:
                raise ValueError(
                    f"Overlapping region nodes on {c}: prev '{prev_n}' "
                    f"end={prev_e} > new '{n}' start={s}"
                )
            prev_e, prev_n = e, n
    return by_chr


def find_region(by_chr, c: str, p: int):
    lst = by_chr.get(c)
    if not lst:
        return None
    starts = [x[0] for x in lst]
    idx = bisect.bisect_right(starts, p) - 1
    if idx >= 0:
        s, e, name = lst[idx]
        if s <= p < e:
            return name
    return None


def validate_snps(snps: pd.DataFrame) -> pd.DataFrame:
    required = {"chr", "pos", "pip", "efo_id"}
    missing = required - set(snps.columns)
    if missing:
        raise KeyError(f"Missing SNP columns: {sorted(missing)}")
    snps = snps.copy()
    snps["pos"] = pd.to_numeric(snps["pos"], errors="coerce")
    snps["pip"] = pd.to_numeric(snps["pip"], errors="coerce")
    bad = snps[snps[["chr", "pos", "pip", "efo_id"]].isna().any(axis=1)]
    if not bad.empty:
        raise ValueError(f"Invalid SNP rows (NaN in chr/pos/pip/efo_id): {len(bad)}")
    if (snps["pip"] < 0).any():
        raise ValueError("Negative PIP detected")
    if (snps["pip"] > 1).any():
        raise ValueError("PIP > 1 detected; expected probability in [0,1]")
    return snps


def build_score_dcts_for_efo(snps: pd.DataFrame, by_chr, efo_id: str) -> dict:
    """Return {agg_method: score_dct} (max, sum) for a single EFO."""
    snps = snps.copy()
    snps["region_node"] = [
        find_region(by_chr, c, int(p))
        for c, p in zip(snps["chr"].values, snps["pos"].values)
    ]
    n_hit = snps["region_node"].notna().sum()
    log.info("SNP -> region hit rate (overall): %d / %d (%.1f%%)",
             n_hit, len(snps), 100 * n_hit / len(snps))
    snps = snps.dropna(subset=["region_node"])

    sub = snps[snps["efo_id"] == efo_id]
    if len(sub) == 0:
        raise RuntimeError(f"No SNPs after region mapping for EFO {efo_id}")

    gb = sub.groupby("region_node")["pip"]
    label = EFO_LABELS.get(efo_id, efo_id)
    if len(sub) < 10:
        log.warning(
            "  EFO %s (%s) has only %d SNP-hits over %d regions; "
            "permutation statistics will be underpowered (exploratory only)",
            efo_id, label, len(sub), gb.ngroups,
        )
    log.info(
        "  %s: %d SNP-hits over %d unique regions; "
        "max range %.3f-%.3f, sum range %.3f-%.3f",
        efo_id, len(sub), gb.ngroups,
        gb.max().min(), gb.max().max(),
        gb.sum().min(), gb.sum().max(),
    )
    return {"max": gb.max().to_dict(), "sum": gb.sum().to_dict()}


# ---- main -------------------------------------------------------------------
def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--efo",
        required=True,
        choices=list(EFO_LABELS.keys()),
        help="EFO id to process (max + sum aggregation in the same job)",
    )
    parser.add_argument(
        "--groupby",
        default=GROUPBY,
        help="adata.obs column for DE grouping (default: cell_type_12Nov2024). "
             "Use cell_state_12Nov2024 for the finer 65-state run.",
    )
    parser.add_argument(
        "--no-de-statistics",
        action="store_true",
        help="Pass statistics=False to adata_combine_de_scores (skip the OOM-prone DE rand_sim "
             "step). Final overlap z-score-mad column is not generated, but raw min(z) remains.",
    )
    parser.add_argument(
        "--tag",
        default="v1",
        help="Output tag, used in result/figure file names (default v1). "
             "Use e.g. v1_cellstate to avoid clobbering cell_type-level outputs.",
    )
    args = parser.parse_args()
    efo_id = args.efo
    label = EFO_LABELS[efo_id]
    groupby = args.groupby
    de_statistics = not args.no_de_statistics
    tag = args.tag
    out_s2c = ROOT / "results" / f"heart_s2c_{tag}_{efo_id}.pkl"
    out_summary = ROOT / "results" / f"heart_s2c_{tag}_{efo_id}_summary.json"
    # cell_type default (tag=v1) writes results/scores/ to match the downstream
    # readers (per_efo_focus.py, merge_and_plot.py); tagged runs use scores_<tag>
    # (e.g. v1_cellstate -> results/scores_v1_cellstate/).
    out_scores_dir = ROOT / "results" / ("scores" if tag == "v1" else f"scores_{tag}")
    out_scores_dir.mkdir(parents=True, exist_ok=True)
    out_fig_dir = ROOT / "figures" / tag
    out_fig_dir.mkdir(parents=True, exist_ok=True)

    random.seed(SEED)
    np.random.seed(SEED)

    snp2cell.util.set_num_cpu(NCPU)
    log.info("=== Per-EFO run: %s (%s) ===", efo_id, label)
    log.info("groupby=%s · de_statistics=%s · tag=%s", groupby, de_statistics, tag)
    log.info("Using %d CPUs (of %d); seed=%d", snp2cell.NCPU, os.cpu_count(), SEED)

    # ---- 1) load eGRN into s2c ----
    log.info("Initializing SNP2CELL object (seed=%d)", SEED)
    s2c = snp2cell.SNP2CELL(seed=SEED)

    log.info("Loading eGRN pickle: %s", EGRN_PKL)
    with open(EGRN_PKL, "rb") as f:
        G = pickle.load(f)
    n_grn_nodes = G.number_of_nodes()
    n_grn_edges = G.number_of_edges()
    log.info("  %d nodes, %d edges", n_grn_nodes, n_grn_edges)
    s2c.add_grn_from_networkx(G)

    # ---- 2) build score_dcts for the chosen EFO only ----
    log.info("Reading SNPs: %s", SNP_CSV)
    snps_raw = pd.read_csv(SNP_CSV)
    snps = validate_snps(snps_raw)
    by_chr = index_region_nodes(G)
    score_dcts = build_score_dcts_for_efo(snps, by_chr, efo_id)

    del G, by_chr, snps, snps_raw
    gc.collect()
    log.info("Freed eGRN/SNP intermediates; gc.collect() done")

    score_keys = []
    log.info("Adding 2 GWAS scores (max + sum) ...")
    for agg in ("max", "sum"):
        score_key = f"{efo_id}_{agg}"
        score_keys.append(score_key)
        log.info("  add_score(%s): %d region-keys", score_key, len(score_dcts[agg]))
        s2c.add_score(
            score_dct=score_dcts[agg],
            score_key=score_key,
            propagate=True,
            statistics=True,
            num_rand=NUM_RAND,
            num_cores=NCPU,
        )

    # ---- 3) load AnnData and compute DE scores ----
    log.info("Loading AnnData: %s", ADATA_PATH)
    ad = sc.read_h5ad(ADATA_PATH)
    if groupby not in ad.obs.columns:
        raise KeyError(f"Missing adata.obs column: {groupby}")
    s = ad.obs[groupby]
    if s.isna().any():
        raise ValueError(f"{groupby} contains {int(s.isna().sum())} NA cells")
    n_groups = int(s.nunique())
    log.info("  shape=%s; %d unique '%s' levels", ad.shape, n_groups, groupby)
    s2c.link_adata(ad)

    log.info("Computing DE scores per group (groupby=%s) ...", groupby)
    s2c.adata_add_de_scores(groupby=groupby)

    s2c.adata = None
    del ad
    gc.collect()
    log.info("adata detached and gc.collect() done; DE scores retained")

    # ---- 4) combine GWAS x DE for the 2 score_keys ----
    log.info("Combining GWAS scores with DE scores (statistics=%s) ...", de_statistics)
    for score_key in score_keys:
        log.info(
            "  adata_combine_de_scores(score_key=%s, suffix=%s, statistics=%s) ...",
            score_key, SUFFIX, de_statistics,
        )
        s2c.adata_combine_de_scores(
            group_key=groupby,
            score_key=score_key,
            suffix=SUFFIX,
            statistics=de_statistics,
        )

    # ---- 5) save s2c object ----
    log.info("Saving s2c object -> %s", out_s2c)
    s2c.save_data(str(out_s2c))

    # ---- 5a) basic figures per score_key ----
    if de_statistics:
        log.info("Generating basic figures -> %s", out_fig_dir)
        for score_key in score_keys:
            try:
                s2c.plot_group_summary(
                    score_key=score_key,
                    regex=f"^min.*{re.escape(score_key)}.*{re.escape(SUFFIX)}$",
                    query=f"{score_key}{SUFFIX} > 5",
                    errorbar="ci",
                    topn=n_groups,
                    figsize=(10, max(5, n_groups * 0.25)),
                )
                plt.suptitle(f"{score_key} — group summary (overlap z-score)")
                for ext in ("pdf", "png"):
                    plt.savefig(out_fig_dir / f"{score_key}_group_summary.{ext}",
                                bbox_inches="tight", dpi=150)
                plt.close("all")
                log.info("  saved group_summary for %s", score_key)
            except Exception as exc:
                log.warning("  plot_group_summary(%s) failed: %s", score_key, exc)

            try:
                plt_df = s2c.get_scores(
                    query=f"~index.str.startswith('chr') and {score_key}__pval < 0.05",
                    regex=f"^min.*{re.escape(score_key)}.*{re.escape(SUFFIX)}$",
                )
                plt_df = plt_df.rename(columns=s2c.rename_column)
                if len(plt_df) > 0:
                    s2c.plot_group_heatmap(
                        plt_df=plt_df,
                        row_pattern=None,
                        n_col=n_groups,
                        genes_per_score=5,
                        transform=("asinh", 0.01),
                        figsize=(max(10, n_groups * 0.5), 10),
                        dendrogram_ratio=(0.2, 0.2),
                    )
                    plt.suptitle(f"{score_key} — group x gene heatmap")
                    for ext in ("pdf", "png"):
                        plt.savefig(out_fig_dir / f"{score_key}_group_heatmap.{ext}",
                                    bbox_inches="tight", dpi=150)
                    plt.close("all")
                    log.info("  saved group_heatmap for %s (%d rows)",
                             score_key, len(plt_df))
                else:
                    log.warning(
                        "  group_heatmap(%s) skipped: no genes pass pval<0.05",
                        score_key,
                    )
            except Exception as exc:
                log.warning("  plot_group_heatmap(%s) failed: %s", score_key, exc)
    else:
        log.info("Skipping tutorial-style figures (statistics=False, no zscore_mad columns)")

    # ---- 5b) export per-score TSVs ----
    log.info("Exporting score tables ...")
    for score_key in score_keys:
        sort_key_zscore = f"{score_key}{SUFFIX}"
        df_gwas = s2c.get_scores(sort_key=sort_key_zscore)
        if sort_key_zscore not in df_gwas.columns:
            raise KeyError(
                f"Expected GWAS z-score column missing: {sort_key_zscore}"
            )
        out_gwas = out_scores_dir / f"{score_key}_gwas_scores.tsv.gz"
        df_gwas.to_csv(out_gwas, sep="\t", compression="gzip")
        log.info("  %s GWAS -> %s (%d rows)", score_key, out_gwas, len(df_gwas))

        # Overlap columns: with statistics=True there is a __zscore_mad final
        # column we can sort by; with statistics=False we have only the raw
        # min(...) column without trailing __zscore_mad.
        if de_statistics:
            overlap_re = f"^min.*{re.escape(score_key)}.*{re.escape(SUFFIX)}$"
            df_overlap = s2c.get_scores(sort_key=sort_key_zscore, regex=overlap_re)
        else:
            overlap_re = f"^min.*{re.escape(score_key)}{re.escape(SUFFIX)}\\)$"
            df_overlap = s2c.get_scores(regex=overlap_re)
        out_overlap = out_scores_dir / f"{score_key}_overlap_scores.tsv.gz"
        df_overlap.to_csv(out_overlap, sep="\t", compression="gzip")
        log.info(
            "  %s OVERLAP -> %s (%d rows x %d cols, statistics=%s)",
            score_key, out_overlap, len(df_overlap), df_overlap.shape[1], de_statistics,
        )

    # ---- summary ----
    summary = {
        "efo_id": efo_id,
        "efo_label": label,
        "egrn": str(EGRN_PKL),
        "snp_csv": str(SNP_CSV),
        "adata": str(ADATA_PATH),
        "groupby": groupby,
        "de_statistics": de_statistics,
        "tag": tag,
        "n_grn_nodes": n_grn_nodes,
        "n_grn_edges": n_grn_edges,
        "n_groups": n_groups,
        "score_keys": score_keys,
        "num_rand": NUM_RAND,
        "ncpu": NCPU,
        "seed": SEED,
        "out_s2c": str(out_s2c),
        "out_scores_dir": str(out_scores_dir),
        "out_fig_dir": str(out_fig_dir),
    }
    with open(out_summary, "w") as f:
        json.dump(summary, f, indent=2)
    log.info("Summary -> %s", out_summary)
    log.info("DONE (EFO %s)", efo_id)


if __name__ == "__main__":
    main()
