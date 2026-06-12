"""Reconstruct the AF sleeve `GENE2CATEGORY` mapping reproducibly.

"""
from __future__ import annotations

import gzip
import logging
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(os.environ.get(
    "SNP2CELL_DATA_ROOT",
    str(Path.home() / "Desktop/project/hypersampling/snp2cell"),
))
SUBMISSION_DIR = Path(__file__).parent.parent

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)

# === CONFIG ===
ENSG_LIST_TXT     = SUBMISSION_DIR / "inputs/AF_user_139_ENSG.txt"
RANKED_TSV        = SUBMISSION_DIR / "inputs/AF_user_139ENSG_to_symbol_ranked.tsv"
PATHWAY_CSV       = SUBMISSION_DIR / "inputs/AF_sleeve_4pathway_curation.csv"
# Optional rebuild path (needs a GENCODE GTF; comment out if not regenerating)
GTF_PATH          = Path.home() / "Desktop/project/hypersampling/ag1/local_inference_env/resources/GRCh38_v32_filtered.gtf"
GWAS_TSV          = ROOT / "results/scores_v1_cellstate/EFO_0000275_max_gwas_scores.tsv.gz"
GW_COL            = "EFO_0000275_max__zscore_mad"
DE_COL_SLEEVE     = "DE_MyocardialSleeveCells__score__zscore_mad"
N_OTHER           = 5


def regenerate_ranked_tsv() -> pd.DataFrame:
    """Rebuild the ENSG → symbol → inner_min table from primary inputs.

    Only needed if you want to regenerate the cached TSV from scratch. Requires
    a GENCODE GTF for ENSG → symbol mapping and the AF snp2cell scores TSV.
    Otherwise `load_ranked_tsv()` reads the cached version.
    """
    log.info("Rebuilding ranked TSV from raw 139 ENSG + GTF + AF scores TSV ...")
    ensg_list = [line.strip() for line in open(ENSG_LIST_TXT) if line.strip()]

    pat_id   = re.compile(r'gene_id "([^"]+)"')
    pat_name = re.compile(r'gene_name "([^"]+)"')
    ensg_set = set(ensg_list)
    ensg2sym: dict[str, str] = {}
    with open(GTF_PATH) as f:
        for line in f:
            if not line or line.startswith("#"): continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] != "gene": continue
            m1 = pat_id.search(cols[8])
            if not m1: continue
            ensg = m1.group(1).split(".")[0]
            if ensg in ensg_set:
                m2 = pat_name.search(cols[8])
                ensg2sym[ensg] = m2.group(1) if m2 else ensg
    log.info("ENSG → symbol mapped: %d / %d", len(ensg2sym), len(ensg_list))

    with gzip.open(GWAS_TSV, "rt") as f:
        header = f.readline().rstrip("\n").split("\t")
    keep = [0, header.index(GW_COL), header.index(DE_COL_SLEEVE)]
    df = pd.read_csv(GWAS_TSV, sep="\t", usecols=keep, compression="gzip")
    df = df.rename(columns={df.columns[0]: "node"}).set_index("node")

    rows = []
    for ensg in ensg_list:
        sym = ensg2sym.get(ensg)
        if sym and sym in df.index:
            gz = float(df.at[sym, GW_COL]); de = float(df.at[sym, DE_COL_SLEEVE])
            rows.append({"ENSG": ensg, "symbol": sym, "in_eGRN": True,
                         "GWAS_z": gz, "sleeve_DE_z": de,
                         "inner_min": float(min(gz, de))})
        else:
            rows.append({"ENSG": ensg, "symbol": sym or "—", "in_eGRN": False,
                         "GWAS_z": np.nan, "sleeve_DE_z": np.nan, "inner_min": np.nan})

    res = pd.DataFrame(rows)
    res_in = res[res["in_eGRN"]].sort_values("inner_min", ascending=False).reset_index(drop=True)
    res_in.to_csv(RANKED_TSV, sep="\t", index=False)
    log.info("Wrote %s", RANKED_TSV)
    return res_in


def load_ranked_tsv() -> pd.DataFrame:
    if RANKED_TSV.exists():
        return pd.read_csv(RANKED_TSV, sep="\t")
    log.info("Cached ranked TSV not found; rebuilding from primary inputs")
    return regenerate_ranked_tsv()


def build_af_sleeve_gene_category() -> dict[str, str]:
    """Return the AF sleeve gene2category dict (41 genes, 5 categories)."""
    # 4-pathway curation
    cur = pd.read_csv(PATHWAY_CSV)
    gene2cat = dict(zip(cur["gene"], cur["category"]))
    pathway_genes = set(gene2cat)
    log.info("4-pathway curation: %d genes", len(pathway_genes))

    # Top N_OTHER by inner_min that are NOT already in the pathway curation
    ranked = load_ranked_tsv()
    candidates = ranked[~ranked["symbol"].isin(pathway_genes)].sort_values(
        "inner_min", ascending=False
    )
    other_top = candidates.head(N_OTHER)["symbol"].tolist()
    log.info('Top %d "other" by inner_min(AF GWAS_z, sleeve DE_z) (outside 4-pathway): %s',
             N_OTHER, other_top)
    for g in other_top:
        gene2cat[g] = "other"

    log.info("Combined gene universe: %d genes, by category: %s",
             len(gene2cat),
             {c: sum(1 for v in gene2cat.values() if v == c)
              for c in ("other","neuro_ion","synaptic","adhesion","cardiac")})
    return gene2cat


GENE2CATEGORY = build_af_sleeve_gene_category()


if __name__ == "__main__":
    print(f"\nFinal gene2category ({len(GENE2CATEGORY)} entries):")
    from collections import defaultdict
    by_cat = defaultdict(list)
    for g, c in GENE2CATEGORY.items():
        by_cat[c].append(g)
    for cat in ("other", "neuro_ion", "synaptic", "adhesion", "cardiac"):
        print(f"  {cat:12s} ({len(by_cat[cat]):2d}): {sorted(by_cat[cat])}")
