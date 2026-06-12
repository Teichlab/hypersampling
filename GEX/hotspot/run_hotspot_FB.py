# run_hotspot.py
import scanpy as sc
import scanpy.external as sce
import anndata as ad
import glob
import pandas as pd
import matplotlib.pyplot as plt
import os

# ---------- I/O ----------
adata_path = "/path/to/data/project/hypersampling/fibroblast/adata/FB_ValveFB_analysed_260127.h5ad"
save_path = "/path/to/data/project/hypersampling/fibroblast/hotspot_result/"
obsm_use = "X_inVAE_umap"
os.makedirs(save_path, exist_ok=True)

# ---------- load ----------
adata = sc.read_h5ad(adata_path)

hvg = adata.var_names
raw_var = adata.raw.var_names
idx = raw_var.get_indexer(hvg)

import numpy as np
if np.any(idx == -1):
    print("Some HVG genes are missing in raw!")


import scipy.sparse as sp

lognorm = adata.raw.X[:, idx]  
lognorm = sp.csr_matrix(lognorm)  

adata.layers["lognorm"] = lognorm

# Run hotspot
import hotspot
hs = hotspot.Hotspot(
    adata,
    layer_key="lognorm",
    model='normal',
    latent_obsm_key=obsm_use,
    umi_counts_obs_key="n_counts"
)

hs.create_knn_graph(
    weighted_graph=False, n_neighbors=30,
)

hs_results = hs.compute_autocorrelations()

hs_genes = hs_results.loc[hs_results.FDR < 0.05].index # Select genes

local_correlations = hs.compute_local_correlations(hs_genes, jobs=12) # jobs for parallelization

modules = hs.create_modules(
    min_gene_threshold=30, core_only=True, fdr_threshold=0.05
)

module_scores = hs.calculate_module_scores()

module_cols = []
for c in module_scores.columns:
    key = f"Module {c}"
    adata.obs[key] = module_scores[c]
    module_cols.append(key)
    
# save results
import pickle

with open(os.path.join(save_path, "hotspot_modules.pkl"), "wb") as f:
    pickle.dump(modules, f)

with open(os.path.join(save_path, "hotspot_module_scores.pkl"), "wb") as f:
    pickle.dump(module_scores, f)

with open(os.path.join(save_path, "hotspot_local_correlations.pkl"), "wb") as f:
    pickle.dump(local_correlations, f)

with open(os.path.join(save_path, "hotspot_autocorrelations.pkl"), "wb") as f:
    pickle.dump(hs_results, f)

adata.write_h5ad(
    os.path.join(save_path, "FB_ValveFB_hotspot_260127.h5ad")
)

print("Hotspot analysis finished successfully.")