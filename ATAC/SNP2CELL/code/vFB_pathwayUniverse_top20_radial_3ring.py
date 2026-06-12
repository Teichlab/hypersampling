"""vFB pathway universe top 20 — 3-ring radial figure (TF — peak — gene).

Thin caller of `pathway_radial.plot_pathway_radial_3ring` (sibling module).

Pathway universe = 81 genes labelled NFKB / TGFB / SMC / NFKB-TGFB by the vFB
curation (`figures/vFB_pathway_grn/vFB_pathway_grn_edges.tsv`). Top 20 by
inner_min(AVS GWAS_z, ValveFibrobalstsImmune DE_z). TFs are data-driven
(top 10 by # peaks bound in the selected peak set).

To reuse for a different cell state / EFO / gene set:
  1. Build a `gene2category` dict mapping gene_symbol → pathway label
  2. Define `CATEGORY_ORDER`, `CATEGORY_COLOR`, `CATEGORY_LABEL`
  3. Set `EFO_ID`, `TARGET_CS`, `EDGE_FILTER_CT` for the new context
  4. Call `plot_pathway_radial_3ring(...)` with the new params

Data root: set the `SNP2CELL_DATA_ROOT` environment variable to the directory
containing `grns/heart_egrn_v1.pkl`, `results/scores_v1_cellstate/*.tsv.gz`,
and `figures/vFB_pathway_grn/vFB_pathway_grn_edges.tsv`. Defaults to the
original analysis path.
"""
from __future__ import annotations

import logging
import os
import sys
from collections import Counter
from pathlib import Path

import pandas as pd

# Self-contained import of the reusable module (sibling file in submission/code/)
sys.path.insert(0, str(Path(__file__).parent))
from pathway_radial import plot_pathway_radial_3ring

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")

# === CONFIG (edit these for a different gene set / EFO / cell state) ===
ROOT = Path(os.environ.get(
    "SNP2CELL_DATA_ROOT",
    str(Path.home() / "Desktop/project/hypersampling/snp2cell"),
))

TARGET_CS       = "ValveFibrobalstsImmune"
EFO_ID          = "EFO_0000266"
EDGE_FILTER_CT  = "ValveFibroblasts"
SCORE_KEY       = f"{EFO_ID}_max__zscore_mad"
DE_COL          = f"DE_{TARGET_CS}__score__zscore_mad"

# Build gene2category from the vFB pathway curation TSV (81-gene universe)
PATHWAY_EDGES_TSV = ROOT / "figures/vFB_pathway_grn/vFB_pathway_grn_edges.tsv"
_edges_full = pd.read_csv(PATHWAY_EDGES_TSV, sep="\t")
GENE2CATEGORY: dict[str, str] = {}
for gene, sub in _edges_full.groupby("target_gene"):
    GENE2CATEGORY[gene] = Counter(sub["target_pathway"]).most_common(1)[0][0]

CATEGORY_ORDER = ("NFKB", "NFKB/TGFB", "TGFB", "SMC")
CATEGORY_COLOR = {
    "NFKB":      "#d62728",   # red (inflammation)
    "NFKB/TGFB": "#9467bd",   # purple (mixed)
    "TGFB":      "#2ca02c",   # green (fibrosis)
    "SMC":       "#8c564b",   # brown (smooth muscle)
}
CATEGORY_LABEL = {
    "NFKB":      "NF-κB\n(inflammation)",
    "NFKB/TGFB": "NF-κB / TGF-β\n(mixed)",
    "TGFB":      "TGF-β\n(fibrosis)",
    "SMC":       "Smooth muscle\ncell phenotype",
}

EGRN_PKL  = ROOT / "grns/heart_egrn_v1.pkl"
GWAS_TSV  = ROOT / f"results/scores_v1_cellstate/{EFO_ID}_max_gwas_scores.tsv.gz"
OUT_STEM  = Path(__file__).parent.parent / "figures/vFB_pathwayUniverse_top20_radial_3ring"

# === RUN ===
result = plot_pathway_radial_3ring(
    egrn_pkl=EGRN_PKL,
    gwas_tsv=GWAS_TSV,
    score_key=SCORE_KEY,
    de_col=DE_COL,
    edge_filter_ct=EDGE_FILTER_CT,
    gene2category=GENE2CATEGORY,
    category_order=CATEGORY_ORDER,
    category_color=CATEGORY_COLOR,
    category_label=CATEGORY_LABEL,
    n_top_genes=20,
    n_peaks_per_gene=3,
    n_top_tfs=10,
    gwas_z_cap=10.0,
    out_stem=OUT_STEM,
    cbar_label="AVS GWAS_z (capped at 10)",
)

print(f"\n=== Output ===\n  {OUT_STEM}.pdf / .png")
print(f"  Genes ({len(result['genes_top'])}): {result['genes_top']}")
print(f"  TFs (data-driven top 10): {result['top_tfs']}")
print(f"  Peaks: {len(result['final_peaks'])}")
print(f"  TF-peak edges: {len(result['tf_peak_edges'])}, "
      f"Peak-gene edges: {len(result['peak_gene_edges'])}")
