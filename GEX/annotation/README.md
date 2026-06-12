# Single-cell QC, integration and annotation

Notebooks implementing the gene-expression (scRNA-seq, snRNA-seq and Multiome) processing pipeline for the adult human heart atlas, from raw count matrices through to annotated cell types and cell states. Notebooks are numbered roughly in order of execution and span three stages.

## Pipeline stages

**Quality control and preprocessing.** Ambient/background RNA removal with CellBender (`remove-background`, per sample); per-sample doublet scoring with Scrublet; automated quality control with autoQC/`sctk` (Gaussian-mixture cell-level calls followed by QC-cluster-level calls); and addition of donor and anatomical metadata. A CellTypist model is also trained and applied to provide coarse reference labels.

**Integration.** Batch-corrected latent representations are learned per major cell type and for the global object using inVAE (primary) and scVI (secondary). Model fitting is run on an HPC cluster as `papermill` array jobs (the `*_master` notebooks are the templates, the `*_array*` notebooks build and submit them). Neighbour graphs, UMAP embeddings and multi-resolution Leiden clusterings are then computed on the inVAE latent space.

**Cell type and cell state annotation.** The integrated global object is clustered into broad cell types; each cell-type object is then over-clustered, cleaned of doublets/low-quality/contaminant clusters with a rules-based marker framework, re-clustered, and annotated to cell states. Per-cell-type annotations are finally collated back into a single global object.

## Note on the annotation notebooks

The individual cell-type objects were distributed among co-authors for manual cell-state annotation, with the final labels agreed by group consensus. Only one of these per-cell-type annotation notebooks — for **atrial cardiomyocytes** (`10_remove_doublets_and_annotate___AtrialCardiomyocytes`) — is included here, as an **illustrative example only**. The remaining cell-type annotation notebooks followed the same structure and are not included in this repository.
