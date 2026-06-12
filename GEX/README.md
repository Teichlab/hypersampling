# GEX — single-nucleus RNA-seq analyses

Gene-expression (scRNA-seq / snRNA-seq / Multiome RNA) analyses for the adult human
heart atlas, from raw-count demultiplexing and QC through integration, annotation and
the downstream analyses reported in the paper.

## Sub-modules

Core pipeline:
- **`demux/`** — donor demultiplexing of pooled samples with souporcell and
  GenotypeMixtures.
- **`annotation/`** — CellBender, Scrublet, autoQC, inVAE/scVI integration, and
  cell type / cell state annotation. (One per-cell-type annotation notebook is
  included as an illustrative example; see its README.)
- **`latent_comparison/`** — annotation robustness: kNN label recovery between the
  inVAE and scVI latent spaces.
- **`variance_partitioning/`** — variance partitioning and Gini regional-specificity
  of cell-state composition.

Downstream analyses:
- **`cpdb/`** — cell–cell communication in the coronary artery niche (CellPhoneDB).
- **`hotspot/`** — coordinated gene-expression modules (Hotspot) in conduction system,
  smooth muscle and fibroblasts.
- **`Milo_ageing/`** — age-associated differential abundance / expression of valve
  fibroblast states (Milo, edgeR).
- **`Notch/`** — NOTCH2/NOTCH3 neighbourhood comparison across smooth muscle states.
- **`NOVA1/`** — characterisation of NOVA1-expressing atrial endothelial states.
- **`RUNX1/`** — RUNX1 perturbation in cultured human VSMCs: custom transgene
  reference + mapping (`mapping/`), single-cell analysis (`analysis/`), and the
  in-vivo SMC cell-cycle scoring (`cellcycle/`).

## Notes
- Notebooks are not end-to-end runnable; paths are placeholders (`/path/to/...`).
- Some notebooks import the authors' personal helper packages `jctk` / `jcsctk`,
  which are not bundled here.
- Result tables published as Supplementary Tables (Hotspot modules, Milo/GSEA
  outputs) are not duplicated in this repository.
- See each sub-module's `README.md` for execution order, inputs, outputs and software.
