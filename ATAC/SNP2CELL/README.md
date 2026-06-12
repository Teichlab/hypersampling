# SNP2CELL: cardiac GWAS–eGRN integration

Integration of fine-mapped cardiovascular GWAS variants with the healthy adult
heart enhancer gene regulatory network (eGRN) using SNP2CELL v0.3.0. Implements
the "SNP2CELL analysis" Methods (and consumes the variant tables from "GWAS
summary statistics and fine-mapping"). Trait-specific GWAS scores are propagated
across the eGRN by personalised PageRank and overlapped with cell-state
differential-expression scores; results are visualised as three-ring radial
diagrams. The Valve Fibroblasts Immune / aortic-valve-stenosis radial is Fig. 2j;
the AF Myocardial Sleeve Cells and vFB radials are supplementary figures.

The eGRN is built from SCENIC+ eRegulon outputs that were produced **upstream by
another author** (SCENIC+ pipeline, "Gene regulatory network analysis (SCENIC+)"
Methods); those per-cell-type SCENIC+ runs are an external input and are not
included here.

## Pipeline

### code/pipeline/ (core SNP2CELL run)
1. `preprocess_anndata.py` — from the global Multiome RNA h5ad: resolve duplicate gene symbols (keep max-expression ENSG), normalise + log1p, write `heart_multiome_global_for_s2c.h5ad`.
2. `build_heart_egrn.py` — read per-cell-type SCENIC+ `eRegulon_direct.tsv` for the 18 cardiac cell types, build a union TF→region→gene DiGraph (`heart_egrn_v1.pkl`) with per-edge cell-type membership, stats and an 18×18 overlap matrix.
3. `run_snp2cell.py` — per EFO (`--efo EFO_0000275` AF / `EFO_0001645` CAD / `EFO_0000266` AVS): load the eGRN into a SNP2CELL object, map PIP≥0.4 SNPs to eGRN peaks (max + sum aggregation), personalised-PageRank propagation with 1000 permutations, add cell-type/state DE scores, take the inner-minimum of robust z-scores, save SNP2CELL pkl + scores TSV + figures.

### code/ (radial-plot figures and reconstruction helpers)
- `pathway_radial.py` — reusable three-ring radial-figure renderer (inner TF / middle peak / outer gene, coloured by pathway category and GWAS z-score). Imported by the two callers below.
- `AF_sleeve_pathwayUniverse_top15_radial_3ring.py` — thin caller: AF Myocardial Sleeve Cells, 41-gene curated universe, top 15, cell-type group CardiacConductionSystem.
- `vFB_pathwayUniverse_top20_radial_3ring.py` — thin caller: Valve Fibroblasts Immune, 81-gene curated universe, top 20 (AVS); the Fig. 2j radial.
- `build_AF_sleeve_gene_category.py` — reconstruct the AF sleeve gene→category mapping from the curated inputs (optionally re-derive the ranked TSV from a GENCODE GTF + AF scores).
- `build_vFB_pathway_grn_edges.py` — reconstruct `vFB_pathway_grn_edges.tsv` from the vFB DEG list + eGRN, with the curator's manual pathway overrides.
- `group_summary_labeled.py` — replot the per-cell-state SNP2CELL group-summary (inner-min DE/GWAS z) with parent-cell-type colour coding.

## Inputs
`inputs/` holds the curated, kept input files:
- `user_snps.csv` — 655 fine-mapped GWAS SNPs (AF/CAD/AVS, PIP≥0.4) with chr/pos/ref/alt/PIP/EFO/gnomAD AF.
- `cell_hierarchy.tsv` — cell_state → cell_type mapping (65 states, 18 types) with cell counts.
- `AF_user_139_ENSG.txt`, `AF_user_139ENSG_to_symbol_ranked.tsv`, `AF_sleeve_4pathway_curation.csv` — AF sleeve gene universe and pathway curation.
- `VFB_immune_aged_DEG_forSNP2CELL.csv`, `vFB_pathway_grn_edges.tsv` — vFB DEG list and reconstructed pathway eGRN edges.

External inputs (not shipped): the global Multiome RNA h5ad, the per-cell-type SCENIC+ runs (`eRegulon_direct.tsv`), and the built `heart_egrn_v1.pkl` / scores TSVs.

## Outputs
- `heart_egrn_v1.pkl` union eGRN, per-EFO SNP2CELL objects and `*_gwas_scores.tsv.gz` score tables.
- Three-ring radial figures (Fig. 2j vFB/AVS; supplementary AF sleeve and vFB radials) and labelled group-summary plots.

## Software
- SNP2CELL v0.3.0 (personalised PageRank, 1000 permutations); SCENIC+ v1.0a2 (upstream, eGRN source).
- Python: anndata, scanpy, scipy, numpy, pandas, networkx, matplotlib.

## Notes
- NOT end-to-end runnable: external paths appear as `/path/to/...` or as `SNP2CELL_*` environment-variable defaults (e.g. `Path.home()/Desktop/...`); set the env vars to your local copies. Several scripts default their inputs to the bundled `inputs/` directory.
- The eGRN depends on **upstream SCENIC+ eRegulon outputs** that are not included here.
- `inputs/` files are intentionally kept (curated variant tables, gene lists and the cell hierarchy).
- The `build_*` scripts are reconstruction helpers documenting how the curated inputs / pathway edges were derived; they are not required to reproduce the figures from the shipped `inputs/`.
- `build_heart_egrn.py` contains a stray dev review note (a Japanese-language "v2 to-do" comment) with no functional effect.
