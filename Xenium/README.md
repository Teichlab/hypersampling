# Xenium spatial analysis

In situ profiling of multi-region human heart with 10x Xenium: cell-state label
transfer for the Xenium 5K panel and co-registration of post-Xenium H&E and
immunofluorescence imaging onto the Xenium coordinate system. Supports the
single-cell-resolution Xenium niche panels (spatial workflow / niche figures) and
the Xenium 5K coronary/aortic panels (e.g. Fig. nerve-bundle cell identity).

Corresponds to Methods sections "Xenium spatial analysis" (Baysor segmentation,
CellTypist label transfer, NicheCompass niches, ENVI imputation, CellChat,
Xenium 5K) and "Xenium co-registration".

Note: Baysor segmentation, NicheCompass niche identification, ENVI imputation and
CellChat communication are described in the Methods but their code is not included
in this directory; only the CellTypist 5K and co-registration code is provided here.

## Pipeline

### 5k/ (Xenium 5K panel cell-state label transfer)
1. `5k/<sample>/CellTypist_sn_*.ipynb` — per Xenium 5K section: train a CellTypist model
   on region-matched snRNA-seq restricted to the 5001-gene 5K panel, filter cells
   (>=25 counts, >=3 genes), predict cell states, retain confidence > 0.2, and plot.
   Three donor-sample subdirectories (AH13_36, AH14_29, AH14_36) each hold one notebook;
   these are per-sample applications of the same method (AH14_36 reuses the AH13_36 LAD model).

### coregister/ (image-to-Xenium registration and multimodal MuData)
2. `1_find_linked_images.ipynb` — link each Xenium slide-ROI to its H&E and IF image
   files via a curated imaging metadata table; flag multi-image cases.
3. `2_compute_transformations.ipynb` — build the transform registry/config skeleton
   for H&E<->IF, IF<->Xenium DAPI and composed H&E->Xenium mappings.
4. `3_check_overlays.ipynb` — apply transforms and inspect checkerboard/overlay alignments.
5. `4_mudata.ipynb` — assemble the multimodal MuData (Xenium + IF + H&E) with native and
   Xenium-aligned coordinates; sample IF/DAPI intensities and H&E patch features per cell.
6. `5_validation.ipynb` — validate alignment: protein-RNA concordance (AUC), DAPI-vs-Hoechst
   correlation, autofluorescence checks.
7. `6_plots.ipynb` — publication split-view composites (H&E | IF | Xenium) with cell-state overlays.
8. `7_nn_distmat.ipynb` — per-niche nearest-neighbour distance matrices between cell types (KDTree).

Affine transformations are estimated from manual BigWarp (Fiji) landmark correspondences;
landmark placement is done interactively and is not scripted here.

## Inputs
- Xenium segmented single-cell AnnData (Baysor) with cell-state and niche labels.
- Xenium 5K panel sections + region-matched snRNA-seq (5001-gene panel).
- Post-Xenium H&E (NDPI/OME-TIFF) and multiplex IF (OME-TIFF) images.
- BigWarp landmark correspondences and an imaging metadata table.

## Outputs
- Xenium 5K per-cell CellTypist predictions (h5ad + CSV) with confidence scores.
- Affine transforms (H&E<->IF<->Xenium), checkerboard QC overlays.
- Multimodal MuData with IF/DAPI/H&E features mapped onto Xenium cells.
- Alignment-validation metrics/figures; split-view composite plots; NN distance matrices.

## Software
- CellTypist (5K models, region-matched)
- BigWarp + Fiji; scikit-image (affine estimation/warping); openslide, tifffile
- MuData/mudata, Scanpy, AnnData; scipy (KDTree), numpy/pandas, matplotlib/seaborn
- (Methods, code not in this dir): Baysor, NicheCompass, ENVI, CellChat

## Notes
- Notebooks are NOT end-to-end runnable; they document the steps. Donor/sample IDs in
  directory names (AH13_36, AH14_29, AH14_36) are expected and safe.
- The three 5K notebooks are per-sample repeats of one method (two coronary/LAD, one aortic);
  described once here.
- Xenium 5K assay details are a PLACEHOLDER in the Methods; only existing code is mapped.
- All file paths are placeholders (`/path/to/...`); supply your own reference and object paths.
