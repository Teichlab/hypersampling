# Multimodal Hypersampling of the adult human heart

Analysis code for the manuscript *"Multimodal Hypersampling of the adult human
heart resolves tissue-specific cell states and disease-associated variants."*

We profiled 28 anatomical regions of the adult human heart from 36 donors,
combining paired single-nucleus RNA-seq and ATAC-seq (10x Multiome) with spatial
transcriptomics (Visium, Visium HD, Xenium) and imaging. This repository holds the
custom code referenced in the paper's Code Availability statement, organised by
modality.

## Related resources

- **Processed data, fine-tuned sequence models (ChromBPNet, AlphaGenome) and
  SCENIC+ networks:** [Heart Cell Atlas](https://www.heartcellatlas.org/v3)
- **Raw/processed sequencing data:** EGA accessions 6158 and 6538; ENA accession 7778
- **External atherosclerosis Visium data:** https://zenodo.org/records/14007461
- **CardioNav** (AI-powered exploration engine): https://www.heartcellatlas.org/cardionav/

## How to read this repository

This is a curated record of analyses carried out over several years by several
people on several compute systems. It is **not** a single runnable pipeline:

- **Notebooks and scripts are not end-to-end runnable.** They document the analysis
  steps and the exact parameters used.
- **All file paths are placeholders** (`/path/to/...`). Supply your own paths to the
  atlas objects, references and intermediate files.
- **Inputs are the processed objects** released via the Heart Cell Atlas (above),
  not re-derived here from raw reads.
- Each modality directory has its own `README.md` with the execution order, inputs,
  outputs and software for that analysis.

## Repository layout

```
GEX/         single-nucleus RNA-seq: demultiplexing, QC, integration, annotation,
             and downstream analyses (CellPhoneDB, Hotspot, Milo, NOTCH, NOVA1, RUNX1)
ATAC/        single-nucleus ATAC-seq: ArchR processing, chromVAR, SCENIC+/SNP2CELL,
             allele-specific accessibility, and ChromBPNet / AlphaGenome sequence models
VisiumSD/    Visium (55 µm) spatial transcriptomics: niches, deconvolution, OrganAxis
VisiumHD/    Visium HD (2 µm): bin2cell segmentation, TACCO annotation, transmural NMF
Xenium/      Xenium in situ: 5K cell-state transfer and image co-registration
Microscopy/  post-Xenium immunofluorescence: valve macrophage quantification
```

## Methods → code map

Each Methods subsection of the paper maps to code as follows. Some methods were run
with external pipelines or by collaborators and are described in the paper but not
reproduced here; these are listed as *external / not in repo* for transparency.

| Methods subsection | Location |
|---|---|
| Read mapping and donor demultiplexing | `GEX/demux/` |
| Quality control and preprocessing (RNA) | `GEX/annotation/` (steps 1–8) |
| Quality control and preprocessing (ATAC) | `ATAC/ArchR/` (steps 1–4) |
| Single-cell data integration and cell-type annotation | `GEX/annotation/` (inVAE/scVI integration, steps 9–16) |
| Annotation robustness assessment | `GEX/latent_comparison/` |
| Variance partitioning of cell state composition | `GEX/variance_partitioning/` |
| Regional specificity of cell state composition | `GEX/variance_partitioning/` |
| Cell cycle scoring (in vivo SMC proliferation) | `GEX/RUNX1/cellcycle/` |
| Gene expression module analysis (Hotspot) | `GEX/hotspot/` |
| Differential abundance and differential expression (Milo, edgeR) | `GEX/Milo_ageing/` |
| drug2cell analysis | *external / not in repo (drug2cell package, applied in Scanpy)* |
| Cell-cell communication analysis (CellPhoneDB) | `GEX/cpdb/` |
| NOTCH2/NOTCH3 neighbourhood analysis | `GEX/Notch/` |
| Characterisation of NOVA1-expressing endothelial states | `GEX/NOVA1/` |
| Motif enrichment analysis (chromVAR) | `ATAC/chromVAR/` |
| Peak-to-gene linkage | `ATAC/ArchR/9_p2g.r` |
| Visium spatial analysis (structural annotation, cell2location, niches, OrganAxis) | `VisiumSD/` |
| Analysis of public atherosclerotic coronary artery data | `VisiumSD/VisiumSD_atherosclerosis/` |
| Visium HD analysis (bin2cell, TACCO, transmural programmes) | `VisiumHD/` |
| Xenium spatial analysis (CellTypist 5K, co-registration) | `Xenium/` |
| Xenium spatial analysis (Baysor, NicheCompass, ENVI, CellChat) | *described in Methods; code not included* |
| Quantification of macrophages from post-Xenium immunofluorescence | `Microscopy/Valve/` |
| Gene regulatory network analysis (SCENIC+) | *run separately; eGRN outputs consumed by `ATAC/SNP2CELL/`* |
| GWAS summary statistics and fine-mapping | `ATAC/Genetics/ASA/preprocess/` |
| SNP2CELL analysis | `ATAC/SNP2CELL/` |
| Allele-specific accessibility analysis | `ATAC/Genetics/ASA/` |
| Variant effect prediction — fine-tuning ChromBPNet | `ATAC/Genetics/chromBPnet_fine_tune/` |
| Variant scoring with ChromBPNet; nucleotide contribution and motif attribution | `ATAC/Genetics/chromBPNet_apply/` |
| Variant effect prediction — fine-tuning and scoring AlphaGenome | `ATAC/AlphaGenome/` |
| CardioNav interactive viewer | *external: https://www.heartcellatlas.org/cardionav/* |
| RUNX1 manipulation in cultured human VSMCs (reference + mapping) | `GEX/RUNX1/mapping/` |
| RUNX1 manipulation — single-cell RNA-seq analysis | `GEX/RUNX1/analysis/` |

## Notes on scope

- **External helper packages.** A few notebooks import the authors' personal helper
  packages `jctk` / `jcsctk` (general single-cell utilities). These are not bundled
  here; the analyses can be followed without them.
- **Illustrative examples.** Where a step was repeated across many cell types or
  samples by different authors (e.g. per-cell-type cell-state annotation), a single
  representative notebook is included as an example rather than the full set; this is
  noted in the relevant directory README.
- **Result tables.** Large result tables (e.g. Hotspot modules, Milo/GSEA outputs)
  that are published as Supplementary Tables of the paper are not duplicated here.
- **Data privacy.** Internal compute paths, usernames and identifiers have been
  replaced with placeholders. Donor/sample codes that also appear in the paper and
  public data releases are retained.
