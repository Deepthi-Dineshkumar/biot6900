#!/usr/bin/env python
"""
Aim 3, Step 0 -- feasibility inventory before any ligand-receptor inference.

Does three things and nothing else:
  1. prints the exact Level 2 Annotation labels present (so the script that
     follows can name them literally instead of guessing)
  2. builds the patient x cell-type count matrix and writes it to CSV
  3. reports, per cell type, how many treated and untreated patients clear
     the >=20 cell bar -- which is what decides whether the treated arm can
     carry a per-patient comparison at all

Writes nothing except CSVs. No plots, no modelling.

Run on a COMPUTE NODE. Importing anndata on the login node will be killed.
"""

import os
import numpy as np
import pandas as pd
import anndata as ad

BASE = "/scratch/dineshkumar.de/pdac-atlas"
H5AD = f"{BASE}/raw/hwang/geo/GSE202051_totaldata-final-toshare.h5ad"
OUT = f"{BASE}/results/tables"

PATIENT = "pid"
CELLTYPE = "Level 2 Annotation"
TREATMENT = "treatment_status"
UNTREATED_LABEL = "Untreated"   # exact match -- "Untreated" contains "treat"
MIN_CELLS = 20

os.makedirs(OUT, exist_ok=True)

print("loading (backed mode, obs only)...", flush=True)
adata = ad.read_h5ad(H5AD, backed="r")
obs = adata.obs.copy()
adata.file.close()
print(f"  {obs.shape[0]:,} cells\n", flush=True)

# --- 1. what labels actually exist -------------------------------------
print("=" * 70)
print("Level 2 Annotation labels")
print("=" * 70)
ct_counts = obs[CELLTYPE].value_counts()
for label, n in ct_counts.items():
    print(f"  {label!r:45s} {n:>8,}")
print()

print("=" * 70)
print("treatment_status labels")
print("=" * 70)
for label, n in obs[TREATMENT].value_counts().items():
    npat = obs.loc[obs[TREATMENT] == label, PATIENT].nunique()
    print(f"  {label!r:20s} {n:>8,} cells   {npat:>3} patients")
print()

# --- 2. patient x cell-type matrix -------------------------------------
mat = pd.crosstab(obs[PATIENT], obs[CELLTYPE])

# one treatment label per patient (assert it really is one)
grp = obs.groupby(PATIENT, observed=True)[TREATMENT].nunique()
assert (grp == 1).all(), f"patients with >1 treatment label: {grp[grp > 1].index.tolist()}"
pat_treat = obs.groupby(PATIENT, observed=True)[TREATMENT].first()

mat.insert(0, "treatment_status", pat_treat.reindex(mat.index))
mat.insert(1, "arm", np.where(mat["treatment_status"] == UNTREATED_LABEL,
                              "untreated", "treated"))
mat.insert(2, "total_cells", mat[ct_counts.index].sum(axis=1))

path = f"{OUT}/aim3_celltype_counts_per_patient.csv"
mat.to_csv(path)
print(f"wrote {path}")
print(f"  {mat.shape[0]} patients x {len(ct_counts)} cell types\n")

n_treated = int((mat["arm"] == "treated").sum())
n_untreated = int((mat["arm"] == "untreated").sum())
print(f"arms: {n_treated} treated, {n_untreated} untreated\n")

# --- 3. who clears the bar ---------------------------------------------
print("=" * 70)
print(f"patients with >= {MIN_CELLS} cells of each type")
print("=" * 70)
print(f"{'cell type':45s} {'treated':>9s} {'untreated':>10s} {'total':>7s}")
print("-" * 74)

rows = []
for label in ct_counts.index:
    ok = mat[label] >= MIN_CELLS
    t = int((ok & (mat["arm"] == "treated")).sum())
    u = int((ok & (mat["arm"] == "untreated")).sum())
    rows.append({"cell_type": label, "n_treated_ok": t, "n_untreated_ok": u,
                 "n_total_ok": t + u,
                 "frac_treated_ok": t / n_treated,
                 "frac_untreated_ok": u / n_untreated})
    flag = ""
    if t < 8:
        flag = "   <-- treated arm too thin"
    elif t < 12:
        flag = "   <-- treated arm marginal"
    print(f"{label!r:45s} {t:>9d} {u:>10d} {t + u:>7d}{flag}")

summary = pd.DataFrame(rows)
path = f"{OUT}/aim3_celltype_feasibility.csv"
summary.to_csv(path, index=False)
print(f"\nwrote {path}")

# --- 4. how many patients support a sender->receiver pair --------------
# an interaction between type A and type B needs BOTH above the bar in the
# same patient. that is the number that actually limits the comparison.
print("\n" + "=" * 70)
print("patients supporting a sender->receiver pair (both types >= 20 cells)")
print("treated / untreated; pairs with <8 treated are not testable")
print("=" * 70)

keep = summary.loc[summary["n_total_ok"] >= 20, "cell_type"].tolist()
print(f"(restricted to the {len(keep)} cell types present in >=20 patients)\n")

pair_rows = []
for a in keep:
    for b in keep:
        both = (mat[a] >= MIN_CELLS) & (mat[b] >= MIN_CELLS)
        t = int((both & (mat["arm"] == "treated")).sum())
        u = int((both & (mat["arm"] == "untreated")).sum())
        pair_rows.append({"type_a": a, "type_b": b,
                          "n_treated": t, "n_untreated": u, "n_total": t + u})

pairs = pd.DataFrame(pair_rows)
path = f"{OUT}/aim3_pair_feasibility.csv"
pairs.to_csv(path, index=False)

testable = pairs[(pairs["type_a"] != pairs["type_b"]) &
                 (pairs["n_treated"] >= 8)].sort_values("n_treated",
                                                        ascending=False)
print(f"{len(testable)} testable ordered pairs. top 20 by treated support:\n")
print(f"{'sender':30s} {'receiver':30s} {'treat':>6s} {'untr':>6s}")
print("-" * 76)
for _, r in testable.head(20).iterrows():
    print(f"{r['type_a']!r:30s} {r['type_b']!r:30s} "
          f"{r['n_treated']:>6d} {r['n_untreated']:>6d}")

print(f"\nwrote {path}")
print("\nDONE -- aim3 setup check complete")
