#!/usr/bin/env python
"""
040 – Build nuclei AnnData from Cellpose masks and original OME-TIFF.

Each observation is a nucleus. Features are median channel intensities
read from the full-resolution pyramid. Centroids stored in obsm["spatial"].

Usage:
    python 040_make_nuclei_adata.py
"""

import json
import math
import time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import tifffile
import zarr
from scipy import ndimage
from matplotlib.path import Path as MplPath

# ── Parameters (chosen in 030) ────────────────────────────────────────────
BEST_DIAMETER = 20
BEST_NORM_PERCENTILE = 99.9
BEST_TAG = f"d{BEST_DIAMETER}_np{BEST_NORM_PERCENTILE}"

CROP_DIR = Path("./results/010_crop")
MANIFEST = CROP_DIR / "manifest.json"
OUT_DIR = Path("./results/040_make_nuclei_adata")
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_PATH = OUT_DIR / "nuclei.h5ad"

# ── Load manifest ─────────────────────────────────────────────────────────
with open(MANIFEST) as f:
    manifest = json.load(f)

PATH_TO_TIFF = manifest["source_image"]
channel_names = [ch["name"] for ch in manifest["channels"]]
n_channels = len(channel_names)

print(f"Source image: {PATH_TO_TIFF}")
print(f"Cellpose params: {BEST_TAG}")
print(f"Channels: {n_channels}")
print(f"Crops: {len(manifest['crops'])}")
print()

# ── Open pyramid ──────────────────────────────────────────────────────────
t0 = time.time()

with tifffile.TiffFile(PATH_TO_TIFF) as tif:
    series = tif.series[0]
    seg_level = series.levels[int(manifest["segmentation_level"])]

    _store = seg_level.aszarr()
    _obj = zarr.open(_store, mode="r")
    if isinstance(_obj, zarr.hierarchy.Group):
        keys = list(_obj.array_keys())
        arr = _obj[keys[0]] if len(keys) == 1 else _obj["0"]
    else:
        arr = _obj

    all_obs = []
    all_X = []

    for entry in manifest["crops"]:
        cid = entry["crop_id"]
        cdir = CROP_DIR / cid

        # Load mask
        mask_path = cdir / BEST_TAG / "image_cp_masks.tif"
        if not mask_path.exists():
            print(f"  {cid}: mask not found at {mask_path}, skipping")
            continue
        mask = tifffile.imread(str(mask_path))

        # Load metadata
        with open(cdir / "metadata.json") as f:
            meta = json.load(f)

        xmin, ymin, xmax, ymax = meta["seg_level_bbox_xyxy"]

        n_nuclei = int(mask.max())
        if n_nuclei == 0:
            print(f"  {cid}: no nuclei, skipping")
            continue

        label_ids = np.arange(1, n_nuclei + 1)

        # Centroids
        print(f"  {cid}: {n_nuclei} nuclei – centroids...", end=" ", flush=True)
        centroids_yx = np.array(
            ndimage.center_of_mass(mask > 0, mask, label_ids)
        )

        # Quantify one channel at a time
        X_crop = np.zeros((n_nuclei, n_channels), dtype=np.float32)
        for c in range(n_channels):
            ch_data = arr[c, ymin:ymax, xmin:xmax]
            X_crop[:, c] = ndimage.median(ch_data, labels=mask, index=label_ids)
        print(f"quantified {n_channels} channels...", end=" ", flush=True)

        # ROI assignment: point-in-polygon on local centroids
        with open(cdir / "roi_polygons_l0_local.json") as f:
            polys = json.load(f)

        # centroids as (x, y) for matplotlib Path
        centroids_xy = centroids_yx[:, ::-1]  # (n, 2) — x, y

        roi_labels = np.full(n_nuclei, "unassigned", dtype=object)
        for roi_name, coords in polys.items():
            poly_xy = np.array(coords)[:, :2]  # x, y
            path = MplPath(poly_xy)
            inside = path.contains_points(centroids_xy)
            roi_labels[inside] = roi_name

        n_assigned = np.sum(roi_labels != "unassigned")
        print(f"ROI assignment: {n_assigned}/{n_nuclei} assigned", flush=True)

        # Obs records
        for i, lab in enumerate(label_ids):
            all_obs.append({
                "nucleus_id": f"{cid}_{lab:05d}",
                "crop_id": cid,
                "label_in_mask": int(lab),
                "roi": roi_labels[i],
                "centroid_y_local": centroids_yx[i, 0],
                "centroid_x_local": centroids_yx[i, 1],
                "centroid_y_global": centroids_yx[i, 0] + ymin,
                "centroid_x_global": centroids_yx[i, 1] + xmin,
            })

        all_X.append(X_crop)

elapsed = time.time() - t0
print(f"\nQuantification done in {elapsed:.0f}s")

# ── Assemble AnnData ──────────────────────────────────────────────────────
obs_df = pd.DataFrame(all_obs)
obs_df.index = obs_df["nucleus_id"]

X = np.vstack(all_X)

adata = ad.AnnData(
    X=X,
    obs=obs_df,
    var=pd.DataFrame({"channel_name": channel_names}, index=channel_names),
)

adata.obsm["spatial"] = np.column_stack([
    obs_df["centroid_x_global"].values,
    obs_df["centroid_y_global"].values,
])
adata.obsm["spatial_local"] = np.column_stack([
    obs_df["centroid_x_local"].values,
    obs_df["centroid_y_local"].values,
])

adata.uns["cellpose_params"] = {
    "diameter": BEST_DIAMETER,
    "norm_percentile": BEST_NORM_PERCENTILE,
    "tag": BEST_TAG,
}
adata.uns["pixel_size"] = manifest["pixel_size"]
adata.uns["source_image"] = PATH_TO_TIFF

# ── Save ──────────────────────────────────────────────────────────────────
adata.write(OUT_PATH)
print(f"\nAnnData: {adata.shape[0]} nuclei × {adata.shape[1]} channels")
print(adata)
print(f"\nSaved to {OUT_PATH}")