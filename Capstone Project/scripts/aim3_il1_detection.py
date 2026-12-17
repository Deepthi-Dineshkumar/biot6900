#!/usr/bin/env python
"""
Aim 3 diagnostic -- can this dataset see the IL-1 axis at all?

The main run found 7 IL-1 interactions across 43 patients and none reaching
malignant cells. There are two very different explanations and they demand
different responses:

  (A) THRESHOLD ARTIFACT. IL1B/IL1R1 are detected at a real but low rate,
      and expr_prop=0.1 discarded them. Fix = lower the floor for a
      pre-specified pathway and say so in the methods.

  (B) ASSAY FLOOR. Hwang's treated samples are single-NUCLEUS RNA-seq.
      Nuclei hold little cytoplasmic mRNA and secreted cytokine
      transcripts are badly depleted. If IL1B is near-undetectable in the
      sender cells, no threshold rescues it -- the question has to be
      answered with a different measurement (GeoMx spatial, which is
      ROI-level and far deeper per unit) or reframed around the
      downstream NF-kB response instead of the ligand.

This script measures which one it is. It computes nothing else.

Writes CSVs only. Run on a compute node.
"""

import os
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scanpy as sc

BASE = "/scratch/dineshkumar.de/pdac-atlas"
H5AD = f"{BASE}/raw/hwang/geo/GSE202051_totaldata-final-toshare.h5ad"
TAB = f"{BASE}/results/tables"

PATIENT = "pid"
CELLTYPE = "Level 2 Annotation"
TREATMENT = "treatment_status"
UNTREATED_LABEL = "Untreated"

GENES = [
    # the ligands and receptors the hypothesis is about
    "IL1A", "IL1B", "IL1R1", "IL1R2", "IL1RAP", "IL1RN",
    # inflammasome -- IL1B needs processing, so these say whether the
    # machinery is even present
    "NLRP3", "CASP1", "PYCARD",
    # NF-kB downstream -- if these are detected but IL1B is not, that is
    # evidence for the assay floor rather than for an absent circuit
    "NFKB1", "RELA", "NFKBIA", "TNFAIP3",
    # other secreted cytokines, as a reference class: if ALL secreted
    # cytokines are flat on the floor, the assay is the explanation
    "CXCL8", "IL6", "TNF", "CXCL1", "CCL2",
    # housekeeping / highly expressed, as the ceiling for comparison
    "ACTB", "GAPDH", "KRT19", "COL1A1",
]

FOCUS_TYPES = ["Macrophage", "CAF", "myCAF", "Malignant", "Ductal",
               "Vascular", "Pericyte", "CD8+ T", "Dendritic"]

os.makedirs(TAB, exist_ok=True)

print("loading...", flush=True)
adata = sc.read_h5ad(H5AD)
print(f"  {adata.n_obs:,} cells x {adata.n_vars:,} genes\n", flush=True)

# --- is there an assay / technology column? ----------------------------
print("=" * 78)
print("obs columns (looking for an assay / chemistry / technology field)")
print("=" * 78)
for c in adata.obs.columns:
    n = adata.obs[c].nunique()
    if n <= 12:
        vals = sorted(map(str, adata.obs[c].unique()))[:12]
        print(f"  {c:<34s} {n:>5} levels  {vals}")
    else:
        print(f"  {c:<34s} {n:>5} levels")
print()

adata.obs["arm"] = np.where(
    adata.obs[TREATMENT].astype(str) == UNTREATED_LABEL, "untreated", "treated"
)

present = [g for g in GENES if g in adata.var_names]
missing = [g for g in GENES if g not in adata.var_names]
print(f"genes present: {len(present)}/{len(GENES)}")
if missing:
    print(f"MISSING from var_names: {missing}")
print()

sub = adata[:, present].copy()
X = sub.X
if sp.issparse(X):
    X = X.tocsr()
dense = np.asarray(X.todense()) if sp.issparse(X) else np.asarray(X)
det = (dense > 0)

meta = sub.obs[[CELLTYPE, PATIENT, "arm"]].copy()


# ----------------------------------------------------------------------
# 1. detection rate by cell type x arm
# ----------------------------------------------------------------------
rows = []
for ct in FOCUS_TYPES:
    if ct not in meta[CELLTYPE].values:
        continue
    for arm in ["untreated", "treated"]:
        m = (meta[CELLTYPE] == ct).values & (meta["arm"] == arm).values
        n = int(m.sum())
        if n == 0:
            continue
        rec = {"cell_type": ct, "arm": arm, "n_cells": n}
        for j, g in enumerate(present):
            rec[f"{g}_detrate"] = float(det[m, j].mean())
            rec[f"{g}_mean"] = float(dense[m, j].mean())
        rows.append(rec)

bycell = pd.DataFrame(rows)
bycell.to_csv(f"{TAB}/aim3_il1_detection_by_celltype.csv", index=False)

print("=" * 78)
print("DETECTION RATE (fraction of cells with non-zero expression)")
print("expr_prop=0.1 in the main run discarded anything below 0.10")
print("=" * 78)

show = ["IL1B", "IL1A", "IL1R1", "IL1RAP", "IL1R2", "NLRP3", "CASP1",
        "CXCL8", "IL6", "CCL2", "NFKBIA", "ACTB"]
show = [g for g in show if g in present]

hdr = f"{'cell type':<14s} {'arm':<10s} {'n':>7s} " + \
      " ".join(f"{g:>8s}" for g in show)
print(hdr)
print("-" * len(hdr))
for _, r in bycell.iterrows():
    line = f"{r['cell_type']:<14s} {r['arm']:<10s} {r['n_cells']:>7,.0f} "
    line += " ".join(f"{r[f'{g}_detrate']:>8.4f}" for g in show)
    print(line)
print()


# ----------------------------------------------------------------------
# 2. how many patients would clear a given floor
# ----------------------------------------------------------------------
print("=" * 78)
print("PATIENTS CLEARING AN expr_prop FLOOR, per gene x cell type")
print("(patients with >=20 cells of that type; how many have the gene")
print(" detected in at least X% of them)")
print("=" * 78)

key = [("IL1B", "Macrophage"), ("IL1B", "CAF"), ("IL1B", "myCAF"),
       ("IL1B", "Malignant"), ("IL1B", "Dendritic"),
       ("IL1R1", "Malignant"), ("IL1RAP", "Malignant"),
       ("IL1R1", "CAF"), ("CXCL8", "Macrophage"), ("CCL2", "Macrophage")]
floors = [0.01, 0.02, 0.05, 0.10]

rows = []
hdr = f"{'gene':<8s} {'cell type':<14s} {'arm':<10s} {'n_pat':>6s} " + \
      " ".join(f"{'>=' + str(int(f * 100)) + '%':>7s}" for f in floors)
print(hdr)
print("-" * len(hdr))

for g, ct in key:
    if g not in present:
        continue
    j = present.index(g)
    for arm in ["untreated", "treated"]:
        m = (meta[CELLTYPE] == ct).values & (meta["arm"] == arm).values
        if m.sum() == 0:
            continue
        pids = meta.loc[m, PATIENT].values
        props = []
        for pid in np.unique(pids):
            sel = m.copy()
            sel[sel] = (pids == pid)
            if sel.sum() < 20:
                continue
            props.append(det[sel, j].mean())
        props = np.array(props)
        if props.size == 0:
            continue
        counts = [int((props >= f).sum()) for f in floors]
        rows.append({"gene": g, "cell_type": ct, "arm": arm,
                     "n_patients": int(props.size),
                     "median_detrate": float(np.median(props)),
                     **{f"n_ge_{int(f * 100)}pct": c
                        for f, c in zip(floors, counts)}})
        line = f"{g:<8s} {ct:<14s} {arm:<10s} {props.size:>6d} "
        line += " ".join(f"{c:>7d}" for c in counts)
        print(line)

floor_df = pd.DataFrame(rows)
floor_df.to_csv(f"{TAB}/aim3_il1_floor_sweep.csv", index=False)
print()


# ----------------------------------------------------------------------
# 3. the verdict
# ----------------------------------------------------------------------
print("=" * 78)
print("READING")
print("=" * 78)


def rate(gene, ct, arm):
    r = bycell[(bycell["cell_type"] == ct) & (bycell["arm"] == arm)]
    return float(r[f"{gene}_detrate"].iloc[0]) if len(r) else np.nan


for arm in ["untreated", "treated"]:
    il1b_mac = rate("IL1B", "Macrophage", arm)
    cxcl8_mac = rate("CXCL8", "Macrophage", arm)
    ccl2_mac = rate("CCL2", "Macrophage", arm)
    il1r1_mal = rate("IL1R1", "Malignant", arm)
    print(f"\n[{arm}]")
    print(f"  IL1B in macrophages   {il1b_mac:.4f}")
    print(f"  CXCL8 in macrophages  {cxcl8_mac:.4f}   (reference cytokine)")
    print(f"  CCL2 in macrophages   {ccl2_mac:.4f}   (reference cytokine)")
    print(f"  IL1R1 in malignant    {il1r1_mal:.4f}")
    if il1b_mac < 0.02 and cxcl8_mac < 0.02 and ccl2_mac < 0.02:
        print("  -> ALL secreted cytokines on the floor. Points to the")
        print("     ASSAY, not the threshold. Reframe the aim.")
    elif il1b_mac < 0.05 and max(cxcl8_mac, ccl2_mac) > 0.10:
        print("  -> other cytokines detected fine, IL1B specifically low.")
        print("     Could be real biology OR IL1B-specific dropout.")
    elif il1b_mac >= 0.02:
        print("  -> IL1B IS detectable. expr_prop=0.1 was too strict;")
        print("     a lowered floor for this pre-specified pathway is")
        print("     defensible. Check IL1R1 in malignant too -- the")
        print("     interaction needs BOTH ends.")

print("\nDONE -- detection diagnostic complete")
