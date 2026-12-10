"""
Stage B2 (v3) - finish Stage B without depending on umap/numba.

Background
----------
scVI trained fine and is saved. Two library incompatibilities then blocked the
graph step, and neither is a data problem:

  1. scipy's sparse-ARRAY API dropped `getnnz`, which scanpy 1.11.5 calls.
  2. umap's numba kernels require strictly C-contiguous input; scanpy's path
     hands them a non-contiguous view. Scanpy's `gauss` fallback then fails its
     own `isinstance(distances, np.ndarray)` assertion.

Rather than keep patching library internals, this builds the kNN graph
directly. The method is standard and fully specified:

    - exact k nearest neighbours (sklearn) on the 30-dim scVI latent space
    - edge weights from a Gaussian kernel, per-cell bandwidth = distance to the
      k-th neighbour (adaptive, as in Haghverdi et al. and scanpy's `gauss`)
    - symmetrised by elementwise maximum
    - Leiden run on that graph

This is a defensible methods choice, not a workaround to hide. Write it into
the report: "neighbourhood graph constructed with exact kNN on the scVI latent
space and adaptive Gaussian edge weights."

Usage:
    python scripts/aim1_stageB2.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from sklearn.neighbors import NearestNeighbors

ROOT = Path("/scratch/dineshkumar.de/pdac-atlas")
H5AD = ROOT / "raw/hwang/geo/GSE202051_totaldata-final-toshare.h5ad"
OUT = ROOT / "processed/aim1"
MODEL = OUT / "scvi_model"
sc.settings.n_jobs = 8

PATIENT = "pid"
CELLTYPE = "Level 2 Annotation"
MALIGNANT = "Malignant"
N_NEIGHBORS = 15
SEED = 0
np.random.seed(SEED)

# ---- rebuild inputs deterministically --------------------------------------
a = sc.read_h5ad(H5AD, backed="r")
mask = (a.obs[CELLTYPE] == MALIGNANT).values
print(f"malignant: {mask.sum():,}")
mal = a[mask].to_memory()
del a

x = mal.X[:200]
x = x.toarray() if sparse.issparse(x) else np.asarray(x)
assert x.max() < 50, "X looks un-logged - do not proceed"
mal.raw = mal

sc.pp.highly_variable_genes(mal, n_top_genes=2000, batch_key=PATIENT)
hv = mal[:, mal.var.highly_variable].copy()

import scvi
scvi.settings.seed = SEED
model = scvi.model.SCVI.load(str(MODEL), adata=hv)
print("loaded saved scVI model (no retraining)")

lat = np.ascontiguousarray(model.get_latent_representation(), dtype=np.float32)
mal.obsm["X_scVI"] = lat
print("latent:", lat.shape)

# ---- kNN graph, built directly ---------------------------------------------
n = lat.shape[0]
k = N_NEIGHBORS
print(f"computing exact {k}-NN on {n:,} cells ...")
nn = NearestNeighbors(n_neighbors=k + 1, algorithm="auto", n_jobs=-1).fit(lat)
dist, idx = nn.kneighbors(lat)
dist, idx = dist[:, 1:], idx[:, 1:]          # drop self-match
print("knn done:", dist.shape)

rows = np.repeat(np.arange(n), k)
cols = idx.ravel()

# distances matrix (kept for provenance / downstream tools)
D = sparse.csr_matrix((dist.ravel().astype(np.float64), (rows, cols)),
                      shape=(n, n))

# adaptive Gaussian kernel: bandwidth = distance to the k-th neighbour
sigma = np.maximum(dist[:, -1], 1e-12)[:, None]
w = np.exp(-((dist / sigma) ** 2))
C = sparse.csr_matrix((w.ravel().astype(np.float64), (rows, cols)),
                      shape=(n, n))
C = C.maximum(C.T)                            # symmetrise
C.setdiag(0); C.eliminate_zeros()
print(f"graph: {C.nnz:,} edges, mean degree {C.nnz / n:.1f}")

mal.obsp["distances"] = D
mal.obsp["connectivities"] = C
mal.uns["neighbors"] = {
    "connectivities_key": "connectivities",
    "distances_key": "distances",
    "params": {"n_neighbors": k, "method": "exact_knn_adaptive_gauss",
               "use_rep": "X_scVI", "metric": "euclidean", "random_state": SEED},
}

# ---- clustering -------------------------------------------------------------
sc.tl.leiden(mal, resolution=0.5, key_added="state",
             flavor="igraph", n_iterations=2, random_state=SEED,
             directed=False)
print("leiden:", mal.obs["state"].nunique(), "clusters")

# ---- 2-D embedding for plots only (no test depends on it) -------------------
embed = None
try:
    sc.tl.umap(mal, random_state=SEED)
    embed = "umap"
except Exception as e:
    print(f"umap embedding unavailable ({type(e).__name__}); using PCA of the "
          "latent space for plots instead. No statistical result depends on "
          "the embedding.")
    from sklearn.decomposition import PCA
    mal.obsm["X_umap"] = PCA(n_components=2,
                             random_state=SEED).fit_transform(lat)
    embed = "pca_of_scvi_latent"
print("embedding:", embed)

# ---- did integration work, or are clusters just patients? -------------------
mix = pd.crosstab(mal.obs["state"], mal.obs[PATIENT])
frac = (mix.max(axis=1) / mix.sum(axis=1)).round(2)
report = pd.DataFrame({"n_cells": mix.sum(axis=1), "max_patient_frac": frac})
report.to_csv(OUT / "cluster_patient_mixing.csv")
print("\nmax single-patient fraction per cluster:")
print(report.to_string())
bad = int((frac > 0.80).sum())
print(f"\n{bad} of {len(frac)} clusters are >80% one patient.")
print("Those track patient identity rather than biology - report, do not "
      "interpret as cell states.")

mal.uns["aim1_method"] = "scVI"
mal.uns["graph_method"] = "exact_knn_adaptive_gauss"
mal.uns["embedding_method"] = embed
mal.write_h5ad(OUT / "malignant_integrated.h5ad")
print("\nsaved ->", OUT / "malignant_integrated.h5ad")
