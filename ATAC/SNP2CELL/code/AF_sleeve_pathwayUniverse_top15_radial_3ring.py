"""AF MyocardialSleeveCells pathway universe top 15 — 3-ring radial figure.

Thin caller of `pathway_radial.plot_pathway_radial_3ring` (sibling module).

Pathway universe = 41 curated genes:
  * "other"     (5):  EFEMP1, PITX2, PPM1E, OSBPL6, SFRP1 — overall top 5 from
                     the 108-gene user AF SNP list (MAD-inflated master /
                     regulator candidates)
  * "neuro_ion" (10): CACNA1B, CHRM2, GABRB2, GABRB3, GRIA1, HTR4, ITPR1,
                     SLC24A2, SLC8A3, PLCB1
  * "synaptic"  (8):  AMPH, ANKS1B, APBA1, CPLX3, DLGAP1, FRMPD2, PPFIA2,
                     STXBP5L
  * "adhesion"  (15): CDH11, CLSTN2, CNTN1, DPYSL3, ELMO1, EPS8, ERBB4, FGFR2,
                     FLRT2, LRRC4C, NTN1, PTCHD1, SEMA3A, SPARCL1, SPOCK1
  * "cardiac"   (3):  ACTC1, MYL7, SNTB1

Top 15 by inner_min(AF GWAS_z, MyocardialSleeveCells DE_z).
TFs: data-driven top 10 by # peaks bound (cell-type group = CardiacConductionSystem).

Data root: set `SNP2CELL_DATA_ROOT` env var (defaults to original analysis path).
"""
from __future__ import annotations

import logging
import os
import sys
from pathlib import Path

# Self-contained import of the reusable module
sys.path.insert(0, str(Path(__file__).parent))
from pathway_radial import plot_pathway_radial_3ring

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")

# === CONFIG ===
ROOT = Path(os.environ.get(
    "SNP2CELL_DATA_ROOT",
    str(Path.home() / "Desktop/project/hypersampling/snp2cell"),
))

TARGET_CS       = "MyocardialSleeveCells"
EFO_ID          = "EFO_0000275"
EDGE_FILTER_CT  = "CardiacConductionSystem"
SCORE_KEY       = f"{EFO_ID}_max__zscore_mad"
DE_COL          = f"DE_{TARGET_CS}__score__zscore_mad"

GENE2CATEGORY = {
    **{g: "other"      for g in ("EFEMP1","PITX2","PPM1E","OSBPL6","SFRP1")},
    **{g: "neuro_ion"  for g in ("CACNA1B","CHRM2","GABRB2","GABRB3","GRIA1","HTR4","ITPR1","SLC24A2","SLC8A3","PLCB1")},
    **{g: "synaptic"   for g in ("AMPH","ANKS1B","APBA1","CPLX3","DLGAP1","FRMPD2","PPFIA2","STXBP5L")},
    **{g: "adhesion"   for g in ("CDH11","CLSTN2","CNTN1","DPYSL3","ELMO1","EPS8","ERBB4","FGFR2","FLRT2","LRRC4C","NTN1","PTCHD1","SEMA3A","SPARCL1","SPOCK1")},
    **{g: "cardiac"    for g in ("ACTC1","MYL7","SNTB1")},
}
CATEGORY_ORDER = ("other", "neuro_ion", "synaptic", "adhesion", "cardiac")
CATEGORY_COLOR = {
    "other":     "#525252",
    "neuro_ion": "#1f77b4",
    "synaptic":  "#9467bd",
    "adhesion":  "#2ca02c",
    "cardiac":   "#8c564b",
}
CATEGORY_LABEL = {
    "other":     "Other\n(master / regulator)",
    "neuro_ion": "Neurotransmitter\nreceptors / ion ch.",
    "synaptic":  "Synaptic scaffold\n/ vesicle",
    "adhesion":  "Adhesion / guidance\n/ development",
    "cardiac":   "Cardiac contractile\n/ junctional",
}

EGRN_PKL  = ROOT / "grns/heart_egrn_v1.pkl"
GWAS_TSV  = ROOT / f"results/scores_v1_cellstate/{EFO_ID}_max_gwas_scores.tsv.gz"
OUT_STEM  = Path(__file__).parent.parent / "figures/AF_sleeve_pathwayUniverse_top15_radial_3ring"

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
    n_top_genes=15,
    n_peaks_per_gene=3,
    n_top_tfs=10,
    gwas_z_cap=10.0,
    out_stem=OUT_STEM,
    cbar_label="AF GWAS_z (capped at 10)",
)

print(f"\n=== Output ===\n  {OUT_STEM}.pdf / .png")
print(f"  Genes ({len(result['genes_top'])}): {result['genes_top']}")
print(f"  TFs (data-driven top 10): {result['top_tfs']}")
print(f"  Peaks: {len(result['final_peaks'])}")
print(f"  TF-peak edges: {len(result['tf_peak_edges'])}, "
      f"Peak-gene edges: {len(result['peak_gene_edges'])}")
