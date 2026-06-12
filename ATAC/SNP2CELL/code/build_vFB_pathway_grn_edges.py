"""Reconstruct `figures/vFB_pathway_grn/vFB_pathway_grn_edges.tsv`.

"""
from __future__ import annotations

import logging
import os
import pickle
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import Iterable

import networkx as nx
import pandas as pd

ROOT = Path(os.environ.get(
    "SNP2CELL_DATA_ROOT",
    str(Path.home() / "Desktop/project/hypersampling/snp2cell"),
))
SUBMISSION_DIR = Path(__file__).parent.parent
sys.path.insert(0, str(Path(__file__).parent))

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

# === CONFIG ===
# Inputs default to submission/inputs/ if present, else fall back to ROOT
DEG_CSV   = SUBMISSION_DIR / "inputs/VFB_immune_aged_DEG_forSNP2CELL.csv"
if not DEG_CSV.exists():
    DEG_CSV = ROOT / "grn_vfb_sleeve/VFB_immune_aged_DEG_forSNP2CELL.csv"
EGRN_PKL  = ROOT / "grns/heart_egrn_v1.pkl"
# Write reconstructed TSV next to the canonical inputs/ TSV so a diff is easy
OUT_TSV   = SUBMISSION_DIR / "inputs/vFB_pathway_grn_edges_reconstructed.tsv"
EDGE_FILTER_CT = "ValveFibroblasts"
LOGFC_MIN = 0.0
FDR_MAX   = 1.0
MIN_BRIDGE = 1

# Manual curation overrides (set by the original vFB curator on top of Hallmark)
EXTRA_TFS_NFKB:      set[str] = {"PDLIM5"}              # add to TF set as source_pathway="NFKB"
EXTRA_TFS_NFKB_TGFB: set[str] = set()                   # add to TF set as source_pathway="NFKB/TGFB"
EXTRA_GENES_NFKB:    set[str] = {"PDLIM5"}              # PDLIM5 also appears as a target gene
EXTRA_GENES_TGFB:    set[str] = set()
EXTRA_GENES_SMC:     set[str] = {"LMOD1", "PDE5A"}      # vascular SMC markers not in our generic SMC list
# TF exclusions (curator dropped these despite Hallmark membership; comment out
# to get the broader "pure-Hallmark" TF set)
DROP_TFS:            set[str] = {"CEBPB", "ETS2", "KLF9"}

# === MSigDB Hallmark v2023.1 gene sets (gene symbols) ===
HALLMARK_TNFA_NFKB = {
    "ABCA1","ACKR3","AREG","ATF3","ATP2B1","B4GALT1","B4GALT5","BCL2A1","BCL3","BCL6",
    "BHLHE40","BIRC2","BIRC3","BMP2","BTG1","BTG2","BTG3","CCL2","CCL20","CCL4",
    "CCL5","CCN1","CCND1","CCNL1","CCRL2","CD44","CD69","CD80","CD83","CDKN1A",
    "CEBPB","CEBPD","CFLAR","CLCF1","CSF1","CSF2","CXCL1","CXCL10","CXCL11","CXCL2",
    "CXCL3","CXCL6","DDX58","DENND5A","DNAJB4","DRAM1","DUSP1","DUSP2","DUSP4","DUSP5",
    "EDN1","EFNA1","EGR1","EGR2","EGR3","EHD1","EIF1","ETS2","F2RL1","F3",
    "FJX1","FOS","FOSB","FOSL1","FOSL2","FUT4","G0S2","GADD45A","GADD45B","GCH1",
    "GEM","GFPT2","HBEGF","HES1","ICAM1","ICOSLG","ID2","IER2","IER3","IER5",
    "IFIH1","IFIT2","IFNGR2","IL12B","IL15RA","IL18","IL1A","IL1B","IL23A","IL6",
    "IL6ST","IL7R","INHBA","IRF1","IRS2","JAG1","JUN","JUNB","KDM6B","KLF10",
    "KLF2","KLF4","KLF6","KLF9","KYNU","LAMB3","LDLR","LIF","LITAF","MAFF",
    "MAP2K3","MAP3K8","MARCKS","MCL1","MSC","MXD1","MYC","NAMPT","NFAT5","NFE2L2",
    "NFIL3","NFKB1","NFKB2","NFKBIA","NFKBIE","NINJ1","NR4A1","NR4A2","NR4A3","OLR1",
    "PANX1","PDE4B","PDLIM7","PER1","PFKFB3","PHLDA1","PHLDA2","PLAU","PLAUR","PLEK",
    "PLK2","PLPP3","PMEPA1","PNRC1","PPAP2B","PPP1R15A","PTGER4","PTGS2","PTPRE","PTX3",
    "RCAN1","REL","RELA","RELB","RHOB","RIPK2","RNF19B","SAT1","SDC4","SERPINB2",
    "SERPINB8","SERPINE1","SGK1","SIK1","SLC16A6","SLC2A3","SLC2A6","SMAD3","SNN","SOCS3",
    "SOD2","SPHK1","SPSB1","SQSTM1","STAT5A","TANK","TAP1","TGIF1","TIPARP","TLR2",
    "TNC","TNF","TNFAIP3","TNFAIP6","TNFAIP8","TNFRSF9","TNFSF9","TNIP1","TNIP2","TRAF1",
    "TRAF3","TRIB1","TRIB3","TRIP10","TSC22D1","TUBB2A","VEGFA","YRDC","ZBTB10","ZC3H12A",
    "ZFP36",
}
HALLMARK_TGF_BETA = {
    "ACVR1","APC","ARID4B","BCAR3","BMP2","BMPR1A","BMPR2","CDH1","CDK9","CDKN1C",
    "CTNNB1","ENG","FKBP1A","FNTA","FURIN","HDAC1","HIPK2","ID1","ID2","ID3",
    "IFNGR2","JUNB","KLF10","LEFTY2","LTBP2","MAP3K7","NCOR2","NOG","PMEPA1","PPM1A",
    "PPP1CA","PPP1R15A","RAB31","RHOA","SERPINE1","SKI","SKIL","SLC20A1","SMAD3","SMAD6",
    "SMAD7","SMURF1","SMURF2","SPTBN1","SPTLC1","TGFB1","TGFBR1","THBS1","TJP1","TRIM33",
    "UBE2D3","WWTR1","XIAP","ZFYVE16",
}
SMC_CONTRACTILE = {
    "ACTA2","ACTC1","ACTG2","MYH10","MYH11","MYL6","MYL9","MYL12A","MYL12B",
    "MYLK","MYLK3","TPM1","TPM2","TPM4","CNN1","CALD1","TAGLN","TLN1","VCL",
    "SORBS1","SORBS3","PXDN","ANXA6","DSTN","FLNA","FLNC","SMTN","DES",
}


# === STAGE 1 ===
def build_pathway_curation(
    deg_genes: set[str],
    *,
    hallmark_nfkb: set[str] = HALLMARK_TNFA_NFKB,
    hallmark_tgfb: set[str] = HALLMARK_TGF_BETA,
    smc_list:       set[str] = SMC_CONTRACTILE,
    extra_nfkb:     set[str] = EXTRA_GENES_NFKB,
    extra_tgfb:     set[str] = EXTRA_GENES_TGFB,
    extra_smc:      set[str] = EXTRA_GENES_SMC,
    extra_tfs_nfkb:      set[str] = EXTRA_TFS_NFKB,
    extra_tfs_nfkb_tgfb: set[str] = EXTRA_TFS_NFKB_TGFB,
    drop_tfs:       set[str] = DROP_TFS,
    egrn_source_nodes: set[str] | None = None,
) -> tuple[dict[str, str], dict[str, str]]:
    """Return (gene2category, tf2category).

    gene2category: gene → "NFKB" / "TGFB" / "NFKB/TGFB" / "SMC"
    tf2category:   TF   → "NFKB" / "NFKB/TGFB"
    """
    nfkb = hallmark_nfkb | extra_nfkb
    tgfb = hallmark_tgfb | extra_tgfb
    smc  = smc_list      | extra_smc

    def _target_pw(g: str) -> str | None:
        in_n, in_t, in_s = g in nfkb, g in tgfb, g in smc
        if in_n and in_t: return "NFKB/TGFB"
        if in_n:          return "NFKB"
        if in_t:          return "TGFB"
        if in_s:          return "SMC"
        return None

    gene2cat = {g: _target_pw(g) for g in deg_genes}
    gene2cat = {g: c for g, c in gene2cat.items() if c is not None}

    # TF picking: in DEG AND in NFKB or TGFB Hallmark
    tf_pool: set[str] = set()
    for tf in deg_genes:
        if (egrn_source_nodes is not None) and (tf not in egrn_source_nodes):
            continue
        in_n, in_t = tf in nfkb, tf in tgfb
        if in_n and in_t:        tf_pool.add(tf)
        elif in_n:               tf_pool.add(tf)
    # Manual curation
    tf_pool |= (extra_tfs_nfkb | extra_tfs_nfkb_tgfb)
    tf_pool -= drop_tfs
    # Source pathway
    def _src_pw(tf: str) -> str:
        if tf in extra_tfs_nfkb_tgfb: return "NFKB/TGFB"
        if tf in extra_tfs_nfkb:      return "NFKB"
        in_n, in_t = tf in nfkb, tf in tgfb
        if in_n and in_t: return "NFKB/TGFB"
        if in_n:          return "NFKB"
        return "NFKB"     # should not happen with current logic
    tf2cat = {tf: _src_pw(tf) for tf in tf_pool}
    return gene2cat, tf2cat


# === STAGE 2 ===
def _edge_in_ct(G, u, v, ct):
    if not G.has_edge(u, v): return False
    return ct in G[u][v].get("cell_types", frozenset())


def build_edges(
    G: nx.DiGraph,
    gene2cat: dict[str, str],
    tf2cat: dict[str, str],
    *,
    edge_filter_ct: str = "ValveFibroblasts",
    min_bridge: int = 1,
) -> pd.DataFrame:
    rows = []
    for tf in sorted(tf2cat):
        if tf not in G: continue
        tf_peaks = {v for v in G.successors(tf)
                    if v.startswith("chr") and _edge_in_ct(G, tf, v, edge_filter_ct)}
        if not tf_peaks: continue
        gene_bridge: dict[str, int] = defaultdict(int)
        for p in tf_peaks:
            for g in G.successors(p):
                if g.startswith("chr"): continue
                if g not in gene2cat:   continue
                if g == tf:             continue
                if not _edge_in_ct(G, p, g, edge_filter_ct): continue
                gene_bridge[g] += 1
        for g, n in gene_bridge.items():
            if n >= min_bridge:
                rows.append({
                    "source_TF":      tf,
                    "target_gene":    g,
                    "n_peaks_bridge": n,
                    "source_pathway": tf2cat[tf],
                    "target_pathway": gene2cat[g],
                })
    return pd.DataFrame(rows).sort_values(
        ["source_TF", "n_peaks_bridge"], ascending=[True, False]
    ).reset_index(drop=True)


# === MAIN ===
def main():
    deg = pd.read_csv(DEG_CSV, index_col=0)
    deg_up = deg[(deg["logFC"] >= LOGFC_MIN) & (deg["FDR"] <= FDR_MAX)]
    deg_genes = set(deg_up.index)
    log.info("aging-DEG: %d genes", len(deg_genes))

    log.info("Loading heart eGRN ...")
    with open(EGRN_PKL, "rb") as f:
        G: nx.DiGraph = pickle.load(f)
    egrn_source_nodes = {n for n in G.nodes if not n.startswith("chr")}

    gene2cat, tf2cat = build_pathway_curation(
        deg_genes, egrn_source_nodes=egrn_source_nodes
    )
    log.info("gene universe: %d genes; categories: %s",
             len(gene2cat), dict(Counter(gene2cat.values())))
    log.info("TF set: %d TFs (%s)", len(tf2cat), sorted(tf2cat.keys()))

    edges = build_edges(G, gene2cat, tf2cat,
                        edge_filter_ct=EDGE_FILTER_CT, min_bridge=MIN_BRIDGE)
    log.info("Output: %d edges, %d TFs, %d genes",
             len(edges), edges["source_TF"].nunique(), edges["target_gene"].nunique())
    log.info("  by target_pathway: %s", dict(Counter(edges["target_pathway"])))
    log.info("  by source_pathway: %s", dict(Counter(edges["source_pathway"])))

    OUT_TSV.parent.mkdir(parents=True, exist_ok=True)
    edges.to_csv(OUT_TSV, sep="\t", index=False)
    log.info("Wrote: %s", OUT_TSV)


if __name__ == "__main__":
    main()
