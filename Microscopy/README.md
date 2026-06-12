# Microscopy

Quantitative analysis of post-Xenium and standalone microscopy of human heart tissue.

## Contents
- `Valve/` — quantification of macrophage (CD163+) enrichment across the valve leaflet
  fibrosa-to-non-fibrosa axis from post-Xenium immunofluorescence (RareCyte OME-TIFF).
  Cellpose nuclear segmentation, per-crop CD163 thresholding, a local distance-ratio
  axis, and multiple enrichment statistics. See `Valve/README.md` for full Methods,
  Results and per-step pipeline (010_crop -> 020/030 Cellpose -> 040 nuclei AnnData ->
  050 analysis). Corresponds to Methods "Quantification of macrophages from post-Xenium
  immunofluorescence".

## Notes
- Notebooks are NOT end-to-end runnable; they document the analysis. Paths shown as
  `/path/to/...`. `040_make_nuclei_adata.sh` is an HPC submission template (placeholder email).
