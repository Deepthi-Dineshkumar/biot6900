#!/usr/bin/env python
"""
Matrix integrity check -- triggered by ACTB showing 4.5% detection.

ACTB detected in 4.5% of macrophages is not a biological number. Either
the matrix being read is not what we assume, or genes are being indexed
wrongly. Both would affect Aim 2 levels 2-3, which scored .X directly,
so this is checked before any conclusion about IL-1 stands.

The decisive test: log-normalisation is monotonic and maps 0 -> 0. So
.X and layers['counts'] MUST have identical non-zero patterns. If they do
not, .X has been processed beyond log-normalisation and everything scored
on it needs re-examining.

Reads only. Writes one CSV. Run on a compute node.
"""

import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc

BASE = "/scratch/dineshkumar.de/pdac-atlas"
H5AD = f"{BASE}/raw/hwang/geo/GSE202051_totaldata-final-toshare.h5ad"
TAB = f"{BASE}/results/tables"

CELLTYPE = "Level 2 Annotation"
TREATMENT = "treatment_status"
UNTREATED_LABEL = "Untreated"

PROBE = ["ACTB", "GAPDH", "B2M", "MALAT1", "RPL13A", "EEF1A1",
         "KRT19", "COL1A1", "PTPRC", "IL1B", "IL1R1", "IL1RAP"]

print("loading...", flush=True)
adata = sc.read_h5ad(H5AD)
print(f"  {adata.n_obs:,} cells x {adata.n_vars:,} genes\n", flush=True)

# ----------------------------------------------------------------------
# 1. duplicate gene symbols
# ----------------------------------------------------------------------
print("=" * 78)
print("1. DUPLICATE GENE SYMBOLS IN var_names")
print("=" * 78)
vn = pd.Series(adata.var_names)
dup_mask = vn.duplicated(keep=False)
n_dup = int(dup_mask.sum())
print(f"  var_names entries: {len(vn):,}")
print(f"  unique symbols:    {vn.nunique():,}")
print(f"  rows involved in a duplicated symbol: {n_dup:,}")
if n_dup:
    print(f"  example duplicated symbols: "
          f"{sorted(vn[dup_mask].unique())[:15]}")
    probe_dup = [g for g in PROBE if (vn == g).sum() > 1]
    print(f"  PROBE genes that are duplicated: {probe_dup}")
else:
    print("  none -- symbol indexing is unambiguous")
print(f"\n  var columns: {adata.var.columns.tolist()}")
print()

# ----------------------------------------------------------------------
# 2. what is actually in .X vs layers
# ----------------------------------------------------------------------
print("=" * 78)
print("2. MATRIX CONTENTS")
print("=" * 78)
print(f"  layers present: {list(adata.layers.keys())}")
print(f"  raw present:    {adata.raw is not None}")
if adata.raw is not None:
    print(f"  raw shape:      {adata.raw.shape}")

X = adata.X
C = adata.layers["counts"]
print(f"\n  .X      type={type(X).__name__}  dtype={X.dtype}  "
      f"shape={X.shape}")
print(f"  counts  type={type(C).__name__}  dtype={C.dtype}  "
      f"shape={C.shape}")

Xs = X.tocsr() if sp.issparse(X) else sp.csr_matrix(X)
Cs = C.tocsr() if sp.issparse(C) else sp.csr_matrix(C)

print(f"\n  .X      nnz={Xs.nnz:,}   min={Xs.data.min():.4f}  "
      f"max={Xs.data.max():.4f}")
print(f"  counts  nnz={Cs.nnz:,}   min={Cs.data.min():.4f}  "
      f"max={Cs.data.max():.4f}")
print(f"\n  density .X     = {Xs.nnz / (Xs.shape[0] * Xs.shape[1]):.5f}")
print(f"  density counts = {Cs.nnz / (Cs.shape[0] * Cs.shape[1]):.5f}")

integral = np.allclose(Cs.data, np.round(Cs.data))
print(f"  counts are integral: {integral}")
print()

# ----------------------------------------------------------------------
# 3. THE DECISIVE TEST -- identical non-zero patterns?
# ----------------------------------------------------------------------
print("=" * 78)
print("3. NON-ZERO PATTERN: .X vs layers['counts']")
print("log-normalisation maps 0 -> 0, so these MUST match")
print("=" * 78)

same_nnz = (Xs.nnz == Cs.nnz)
print(f"  same number of non-zeros: {same_nnz}  "
      f"({Xs.nnz:,} vs {Cs.nnz:,}, difference {Cs.nnz - Xs.nnz:+,})")

# compare patterns on a random sample of cells (full comparison is heavy)
rng = np.random.default_rng(0)
idx = rng.choice(Xs.shape[0], size=min(3000, Xs.shape[0]), replace=False)
idx.sort()
xb = (Xs[idx] != 0)
cb = (Cs[idx] != 0)
diff = int((xb != cb).nnz)
print(f"  on a 3,000-cell sample: {diff:,} positions differ")

if diff == 0 and same_nnz:
    print("\n  -> PATTERNS MATCH. .X is a faithful log-normalisation of")
    print("     counts. Low ACTB detection is then a property of the")
    print("     DATA, not of the matrix. Proceed to step 4.")
else:
    print("\n  -> PATTERNS DIFFER. .X has been processed beyond")
    print("     log-normalisation (filtered, denoised, or imputed).")
    print("     Anything scored on .X must be re-examined -- this")
    print("     includes Aim 2 levels 2 and 3.")
    only_c = int((cb > xb).nnz)
    only_x = int((xb > cb).nnz)
    print(f"     non-zero in counts but ZERO in .X: {only_c:,}")
    print(f"     non-zero in .X but ZERO in counts: {only_x:,}")
print()

# ----------------------------------------------------------------------
# 4. per-gene detection, both matrices side by side
# ----------------------------------------------------------------------
print("=" * 78)
print("4. DETECTION RATE PER GENE, .X vs counts (all cells)")
print("=" * 78)
print(f"{'gene':<10s} {'n_cols':>7s} {'det(.X)':>10s} {'det(counts)':>12s} "
      f"{'mean_count':>11s}")
print("-" * 54)

rows = []
for g in PROBE:
    hits = np.where(adata.var_names == g)[0]
    if len(hits) == 0:
        print(f"{g:<10s} {'ABSENT':>7s}")
        continue
    j = hits[0]
    dx = float((Xs[:, j] != 0).nnz / Xs.shape[0])
    dc = float((Cs[:, j] != 0).nnz / Cs.shape[0])
    mc = float(Cs[:, j].mean())
    rows.append({"gene": g, "n_columns": len(hits),
                 "det_X": dx, "det_counts": dc, "mean_count": mc})
    print(f"{g:<10s} {len(hits):>7d} {dx:>10.4f} {dc:>12.4f} {mc:>11.4f}")

pd.DataFrame(rows).to_csv(f"{TAB}/aim3_matrix_qc_genes.csv", index=False)
print()

# ----------------------------------------------------------------------
# 5. library depth -- is the data simply shallow?
# ----------------------------------------------------------------------
print("=" * 78)
print("5. LIBRARY DEPTH BY CELL TYPE AND ARM")
print("a cell with ~1,000 detected genes will miss most of the")
print("transcriptome; that alone can explain low ACTB")
print("=" * 78)

obs = adata.obs.copy()
obs["arm"] = np.where(obs[TREATMENT].astype(str) == UNTREATED_LABEL,
                      "untreated", "treated")
obs["_ngenes"] = np.asarray((Cs != 0).sum(axis=1)).ravel()
obs["_ncounts"] = np.asarray(Cs.sum(axis=1)).ravel()

focus = ["Macrophage", "CAF", "Malignant", "Ductal", "Dendritic", "CD8+ T"]
print(f"{'cell type':<14s} {'arm':<10s} {'n':>7s} {'med genes':>10s} "
      f"{'med counts':>11s}")
print("-" * 56)
for ct in focus:
    for arm in ["untreated", "treated"]:
        m = (obs[CELLTYPE] == ct) & (obs["arm"] == arm)
        if m.sum() == 0:
            continue
        print(f"{ct:<14s} {arm:<10s} {int(m.sum()):>7,} "
              f"{obs.loc[m, '_ngenes'].median():>10,.0f} "
              f"{obs.loc[m, '_ncounts'].median():>11,.0f}")

print(f"\noverall median genes/cell:  {obs['_ngenes'].median():,.0f}")
print(f"overall median counts/cell: {obs['_ncounts'].median():,.0f}")

print("\nDONE -- matrix QC complete")
