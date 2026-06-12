#!/usr/bin/env python
"""build_heart_egrn.py

Build heart union eGRN from SCENIC+ runs (18 cardiac cell types) for SNP2CELL.
v1: union, no filter, edge attrs = etype/cell_types/n_cell_types.

Cite:
    Bravo Gonzalez-Blas et al., Nat Methods 2023 (SCENIC+);
    Teichlab/snp2cell GitHub HEAD.
"""
from __future__ import annotations

import json
import logging
import os
import pickle
import sys
from collections import Counter
from pathlib import Path

import networkx as nx
import pandas as pd

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    datefmt="%Y-%m-%d %H:%M:%S",
)
log = logging.getLogger(__name__)

# ---- paths ----
# SCENICPLUS_ROOT is an external input (per-cell-type SCENIC+ runs, not shipped in
# the bundle); set SCENICPLUS_ROOT to your local copy. OUT_DIR defaults bundle-relative.
SCENICPLUS_ROOT = Path(os.environ.get(
    "SCENICPLUS_ROOT",
    "/path/to/data/project/hypersampling/"
    "analysis/pipeline/runs/scenicplus",
))
OUT_DIR = Path(os.environ.get(
    "SNP2CELL_GRN_DIR", str(Path(__file__).resolve().parents[2] / "grns")
))
OUT_DIR.mkdir(parents=True, exist_ok=True)

OUT_PKL = OUT_DIR / "heart_egrn_v1.pkl"
OUT_STATS = OUT_DIR / "heart_egrn_v1_stats.json"
OUT_OVERLAP = OUT_DIR / "heart_egrn_v1_celltype_overlap_matrix.csv"

CELL_TYPES = [
    "Adipocytes",
    "AtrialCardiomyocytes",
    "VentricularCardiomyocytes",
    "CardiacConductionSystem",
    "EndocardialCells",
    "EndothelialCells",
    "EpicardialCells",
    "Fibroblasts",
    "NerveFibroblasts",
    "ValveFibroblasts",
    "LymphaticEndothelialCells",
    "LymphoidCellsB",
    "LymphoidCellsNonB",
    "MastCells",
    "MyeloidCells",
    "NeuralCells",
    "Pericytes",
    "SmoothMuscleCells",
]

CT_DIR_DEFAULT_SUFFIX = "_with_latents.multiVI.cell_state_12Nov2024"
CT_DIR_OVERRIDES = {
    "EndocardialCells":          "_with_multiVI.multiVI.cell_state_12Nov2024",
    "EpicardialCells":           "_with_multiVI.multiVI.cell_state_12Nov2024",
    "LymphaticEndothelialCells": "_with_multiVI.multiVI.cell_state_12Nov2024",
    "MastCells":                 "_with_multiVI.multiVI.cell_state_12Nov2024",
}


def ct_dir(ct: str) -> Path:
    suffix = CT_DIR_OVERRIDES.get(ct, CT_DIR_DEFAULT_SUFFIX)
    return SCENICPLUS_ROOT / f"{ct}{suffix}"


def pre_fit_check() -> None:
    log.info("Pre-fit: checking inputs for %d cell types", len(CELL_TYPES))
    missing = []
    for ct in CELL_TYPES:
        p = ct_dir(ct) / "outs" / "eRegulon_direct.tsv"
        if not p.exists():
            missing.append(str(p))
        else:
            log.info("  OK: %s (%d MB)", p, p.stat().st_size // (1024 * 1024))
    if missing:
        log.error("Missing inputs:\n%s", "\n".join(missing))
        sys.exit(1)


def load_eregulon(ct: str) -> pd.DataFrame:
    p = ct_dir(ct) / "outs" / "eRegulon_direct.tsv"
    df = pd.read_csv(p, sep="\t", usecols=["TF", "Region", "Gene"], dtype=str)
    df = df.dropna().drop_duplicates()
    log.info("  %s: %d unique TF-Region-Gene triplets", ct, len(df))
    return df


def build_edge_table() -> pd.DataFrame:
    log.info("Building edge table from %d cell types", len(CELL_TYPES))
    chunks = []
    for ct in CELL_TYPES:
        df = load_eregulon(ct)
        chunks.append(
            pd.DataFrame(
                {
                    "u": df["TF"].values,
                    "v": df["Region"].values,
                    "etype": "TF2R",
                    "ct": ct,
                }
            )
        )
        chunks.append(
            pd.DataFrame(
                {
                    "u": df["Region"].values,
                    "v": df["Gene"].values,
                    "etype": "R2G",
                    "ct": ct,
                }
            )
        )
    edges = pd.concat(chunks, ignore_index=True).drop_duplicates()
    log.info("Total raw (u,v,etype,ct) rows: %d", len(edges))
    return edges


def aggregate_edges(edges: pd.DataFrame) -> pd.DataFrame:
    log.info("Aggregating edges by (u,v,etype) ...")
    agg = (
        edges.groupby(["u", "v", "etype"], sort=False)["ct"]
        .apply(lambda s: frozenset(s))
        .reset_index(name="cell_types")
    )
    agg["n_cell_types"] = agg["cell_types"].map(len)
    log.info("Unique edges after aggregation: %d", len(agg))
    return agg


def build_graph(agg: pd.DataFrame) -> nx.DiGraph:
    log.info("Building networkx DiGraph ...")
    G = nx.DiGraph()
    for u, v, et, cts, n in agg[
        ["u", "v", "etype", "cell_types", "n_cell_types"]
    ].itertuples(index=False, name=None):
        G.add_edge(u, v, etype=et, cell_types=cts, n_cell_types=n)
    log.info(
        "Graph: %d nodes, %d edges", G.number_of_nodes(), G.number_of_edges()
    )
    return G


def compute_stats(G: nx.DiGraph, agg: pd.DataFrame) -> dict:
    log.info("Computing stats ...")
    n_tf2r = int((agg["etype"] == "TF2R").sum())
    n_r2g = int((agg["etype"] == "R2G").sum())
    nct_hist = Counter(agg["n_cell_types"].tolist())
    per_ct_uniq_edges = {
        ct: int(
            (
                (agg["n_cell_types"] == 1)
                & (agg["cell_types"].map(lambda s: ct in s))
            ).sum()
        )
        for ct in CELL_TYPES
    }
    per_ct_total_edges = {
        ct: int(agg["cell_types"].map(lambda s: ct in s).sum())
        for ct in CELL_TYPES
    }
    return {
        "n_nodes": int(G.number_of_nodes()),
        "n_edges": int(G.number_of_edges()),
        "n_edges_TF2R": n_tf2r,
        "n_edges_R2G": n_r2g,
        "n_cell_types_histogram": {
            str(k): int(v) for k, v in sorted(nct_hist.items())
        },
        "n_core_edges_n18": int((agg["n_cell_types"] == 18).sum()),
        "n_unique_edges_n1": int((agg["n_cell_types"] == 1).sum()),
        "per_celltype_unique_edges": per_ct_uniq_edges,
        "per_celltype_total_edges": per_ct_total_edges,
        "cell_types": CELL_TYPES,
    }


def compute_overlap_matrix(agg: pd.DataFrame) -> pd.DataFrame:
    log.info("Computing 18x18 overlap matrix ...")
    M = pd.DataFrame(0, index=CELL_TYPES, columns=CELL_TYPES, dtype=int)
    for cts in agg["cell_types"]:
        cts_list = list(cts)
        for a in cts_list:
            for b in cts_list:
                M.at[a, b] += 1
    return M


def verify_pickle_roundtrip(G: nx.DiGraph, path: Path) -> None:
    log.info("Pickle roundtrip check ...")
    with open(path, "rb") as f:
        G2 = pickle.load(f)
    assert G.number_of_nodes() == G2.number_of_nodes()
    assert G.number_of_edges() == G2.number_of_edges()
    sample_edge = next(iter(G2.edges(data=True)))
    log.info("  OK: %d nodes, %d edges match", G2.number_of_nodes(), G2.number_of_edges())
    log.info("  sample edge: %s", sample_edge)


def main() -> None:
    pre_fit_check()
    edges = build_edge_table()
    agg = aggregate_edges(edges)
    G = build_graph(agg)

    log.info("Saving pickle to %s ...", OUT_PKL)
    with open(OUT_PKL, "wb") as f:
        pickle.dump(G, f, protocol=pickle.HIGHEST_PROTOCOL)
    log.info("  written: %.2f GB", OUT_PKL.stat().st_size / 1e9)

    stats = compute_stats(G, agg)
    with open(OUT_STATS, "w") as f:
        json.dump(stats, f, indent=2)
    log.info("Stats written to %s", OUT_STATS)

    M = compute_overlap_matrix(agg)
    M.to_csv(OUT_OVERLAP)
    log.info("Overlap matrix written to %s", OUT_OVERLAP)

    verify_pickle_roundtrip(G, OUT_PKL)
    log.info("DONE")


if __name__ == "__main__":
    main()
