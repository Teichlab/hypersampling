# ATAC — chromatin accessibility analyses

Single-nucleus ATAC-seq analyses from the 10x Multiome data, from core processing
through to disease-variant interpretation. Cell type/state labels are transferred
from the paired snRNA-seq atlas (see `../GEX/`).

## Sub-modules

- **`ArchR/`** — core snATAC processing with ArchR (arrow files, QC, pseudobulk peak
  calling, matrix exports, bigWigs, peak-to-gene links). Upstream of everything below.
- **`chromVAR/`** — transcription-factor motif activity (cisBP and JASPAR2024
  collections); source of the RUNX1 and PITX2 motif-accessibility results.
- **`SNP2CELL/`** — propagation of GWAS signal across the cell-state SCENIC+ eGRN to
  prioritise disease-relevant regulatory programmes (e.g. Valve Fibroblasts Immune).
- **`Genetics/`** — three genetics sub-pipelines, each with its own README:
  - `ASA/` — allele-specific accessibility / expression and QTL mapping at GWAS variants.
  - `chromBPnet_fine_tune/` — fine-tuning ChromBPNet per cell type.
  - `chromBPNet_apply/` — variant scoring, attribution and motif matching with ChromBPNet.
- **`AlphaGenome/`** — fine-tuning and variant scoring with a PyTorch AlphaGenome model
  across 65 cell states.

## Notes
- Notebooks/scripts are not end-to-end runnable; paths are placeholders (`/path/to/...`).
- SCENIC+ gene regulatory networks were generated with the SCENIC+ pipeline (see the
  paper Methods); `SNP2CELL/` consumes those eGRN outputs as input.
- See each sub-module's `README.md` for execution order, inputs, outputs and software.
