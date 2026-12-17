#!/usr/bin/env python
"""
Aim 2b, final run -- patient-level classification with a correctly
specified control and a sampling-zero filter.

DISCLOSURE. This is the third and last analysis of this aim. All three
are reported in the write-up:

  attempt 1  cell-level, 2,000 HVGs, GroupKFold
             naive k-fold AUC 0.9984 vs grouped 0.6861 (leakage +0.312);
             after depth matching n_genes alone beat 2,000 genes
             (patient AUC 0.8417 vs 0.7917) and the expression model sat
             inside its permutation null (max 0.8361, p = 0.095).
             SHAP program enrichment retracted: 15/15 NRP genes pointed
             untreated, opposite to Aim 1.

  attempt 2  patient-level pseudobulk, in-fold selection
             PRIMARY 0.8600 (p = 0.0099), BENCHMARK pb_nrp alone 0.8287,
             SECONDARY programs 0.7712, BASELINE 0.9150 (p = 0.0099).
             The baseline cleared, which by the pre-specified rule meant
             stop -- but that baseline was mis-specified (below).

  attempt 3  this script.

WHAT CHANGED AND WHY, fixed before this run
-------------------------------------------
1. THE BASELINE WAS WRONG. Attempt 2's "patient depth features" were
   median_genes_per_cell, total_counts AND n_cells. n_cells is not a
   technical measure -- the collapse in recoverable malignant cells
   (median 65 treated vs 3,193 untreated) is the dominant BIOLOGICAL
   effect of chemoradiation and the reason this project uses pseudobulk
   at all. total_counts inherits the same contamination, being
   n_cells x depth. So that control conflated artefact with the
   strongest real treatment signature in the data and its 0.9150 cannot
   be read either way.

   Here the two are separated:
     TECHNICAL  median genes per cell + mean counts per cell -- per-cell
                quantities, free of how many cells were recovered. This
                is the control. If it clears, expression results are not
                interpretable.
     DEPLETION  n_cells alone -- reported as a biological predictor in
                its own right, never as a control.

2. SAMPLING ZEROS. Treated patients contribute far less malignant RNA in
   total, so low-abundance genes are absent from their pseudobulk purely
   by sampling. Attempt 2's stability selection showed it: 25 of 30
   genes pointed untreated and nearly all sat at 0.01-2.9 mean
   expression. CPM fixes scale, not detection. Genes are therefore
   restricted to those with CPM >= 1 in at least 90% of patients. The
   filter is UNSUPERVISED -- it never consults the treatment label.

Nothing else moves: same CV, same in-fold selection, same 100-shuffle
nulls, same model. This runs once and the aim closes on its result
whatever that is.
"""

import os
import glob
import warnings
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import mannwhitneyu

warnings.filterwarnings("ignore")

import scanpy as sc
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import RepeatedStratifiedKFold
from sklearn.metrics import roc_auc_score
from sklearn.preprocessing import StandardScaler

BASE = "/scratch/dineshkumar.de/pdac-atlas"
H5AD = f"{BASE}/raw/hwang/geo/GSE202051_totaldata-final-toshare.h5ad"
SIG = f"{BASE}/raw/signatures"
TAB = f"{BASE}/results/tables"

PATIENT, CELLTYPE = "pid", "Level 2 Annotation"
TREATMENT, UNTREATED_LABEL = "treatment_status", "Untreated"
MALIGNANT = "Malignant"
MIN_CELLS = 20
N_SELECT = 1000
N_SPLITS, N_REPEATS = 5, 20
N_PERM = 100
CPM_FLOOR = 1.0          # gene must reach this CPM ...
PATIENT_FRAC = 0.90      # ... in at least this fraction of patients
SEED = 0

rng = np.random.default_rng(SEED)
np.random.seed(SEED)
os.makedirs(TAB, exist_ok=True)

# ----------------------------------------------------------------------
# pseudobulk
# ----------------------------------------------------------------------
print("loading...", flush=True)
a = sc.read_h5ad(H5AD)
a = a[a.obs[CELLTYPE] == MALIGNANT].copy()
a.obs["arm"] = np.where(a.obs[TREATMENT].astype(str) == UNTREATED_LABEL, 0, 1)
c = a.obs[PATIENT].value_counts()
keep = c[c >= MIN_CELLS].index.tolist()
a = a[a.obs[PATIENT].isin(keep)].copy()

C = a.layers["counts"]
C = C.tocsr() if sp.issparse(C) else sp.csr_matrix(C)

rows, idx, meta = [], [], []
for pid in keep:
    m = (a.obs[PATIENT] == pid).values
    v = np.asarray(C[m].sum(axis=0)).ravel()
    ng = np.asarray((C[m] != 0).sum(axis=1)).ravel()
    rows.append(v)
    idx.append(pid)
    meta.append({"pid": pid, "arm": int(a.obs.loc[m, "arm"].iloc[0]),
                 "n_cells": int(m.sum()),
                 "median_genes_per_cell": float(np.median(ng)),
                 "total_counts": float(v.sum())})

M = np.vstack(rows)
lib = M.sum(axis=1, keepdims=True)
cpm_lin = M / lib * 1e6
expr_all = pd.DataFrame(np.log2(cpm_lin + 1), index=idx,
                        columns=a.var_names)
md = pd.DataFrame(meta).set_index("pid")
md["mean_counts_per_cell"] = md["total_counts"] / md["n_cells"]
y = md["arm"].values.astype(int)

print(f"  {len(idx)} patients ({int(y.sum())} treated, "
      f"{int((1 - y).sum())} untreated)", flush=True)

# how unequal are the pseudobulk libraries? state it, do not assume it
tl = md.loc[md["arm"] == 1, "total_counts"]
ul = md.loc[md["arm"] == 0, "total_counts"]
print(f"\n  pseudobulk library size (total counts per patient)", flush=True)
print(f"    treated   median {tl.median():>12,.0f}", flush=True)
print(f"    untreated median {ul.median():>12,.0f}", flush=True)
print(f"    ratio     {ul.median() / tl.median():>6.1f}x", flush=True)
print(f"  malignant cells per patient", flush=True)
print(f"    treated   median {md.loc[md['arm'] == 1, 'n_cells'].median():>6,.0f}",
      flush=True)
print(f"    untreated median {md.loc[md['arm'] == 0, 'n_cells'].median():>6,.0f}",
      flush=True)

# ----------------------------------------------------------------------
# unsupervised sampling-zero filter
# ----------------------------------------------------------------------
reach = (cpm_lin >= CPM_FLOOR).mean(axis=0)
mask = reach >= PATIENT_FRAC
expr = expr_all.loc[:, mask]
print(f"\n  gene filter: CPM >= {CPM_FLOOR} in >= {PATIENT_FRAC:.0%} "
      f"of patients (label never used)", flush=True)
print(f"    {expr_all.shape[1]:,} genes in -> {expr.shape[1]:,} retained",
      flush=True)
expr.to_csv(f"{TAB}/aim2b_final_pseudobulk.csv")

# ----------------------------------------------------------------------
# program scores, computed on the filtered matrix
# ----------------------------------------------------------------------
pb = sc.AnnData(X=expr.values.copy(), var=pd.DataFrame(index=expr.columns))
pb.obs_names = expr.index
prog_cols = []
for path in sorted(glob.glob(f"{SIG}/*_genes.txt")):
    name = os.path.basename(path).replace("_genes.txt", "")
    with open(path) as fh:
        genes = [g.strip() for g in fh
                 if g.strip() and g.strip() in pb.var_names]
    if len(genes) < 5:
        continue
    sc.tl.score_genes(pb, genes, score_name=f"pb_{name}", random_state=SEED)
    prog_cols.append(f"pb_{name}")
programs = pd.DataFrame({c: pb.obs[c].values for c in prog_cols},
                        index=pb.obs_names)
print(f"  {len(prog_cols)} program scores on filtered genes", flush=True)


# ----------------------------------------------------------------------
# CV with in-fold selection
# ----------------------------------------------------------------------
def cv_auc(X, y, select=True, n_select=N_SELECT, seed=SEED,
           return_genes=False):
    X = np.asarray(X, dtype=float)
    rskf = RepeatedStratifiedKFold(n_splits=N_SPLITS, n_repeats=N_REPEATS,
                                   random_state=seed)
    aucs, chosen = [], {}
    for tr, te in rskf.split(X, y):
        Xtr, Xte = X[tr], X[te]
        if select and Xtr.shape[1] > n_select:
            t = np.abs(Xtr[y[tr] == 1].mean(0) - Xtr[y[tr] == 0].mean(0)) / \
                (Xtr.std(0) + 1e-8)
            top = np.argsort(t)[::-1][:n_select]
            Xtr, Xte = Xtr[:, top], Xte[:, top]
            if return_genes:
                for j in top[:50]:
                    chosen[j] = chosen.get(j, 0) + 1
        s = StandardScaler().fit(Xtr)
        clf = LogisticRegression(C=0.1, max_iter=5000,
                                 class_weight="balanced")
        clf.fit(s.transform(Xtr), y[tr])
        p = clf.predict_proba(s.transform(Xte))[:, 1]
        if len(np.unique(y[te])) == 2:
            aucs.append(roc_auc_score(y[te], p))
    m, sd = float(np.mean(aucs)), float(np.std(aucs))
    return (m, sd, chosen) if return_genes else (m, sd)


def null_dist(X, y, select, n_select=N_SELECT):
    out = []
    for i in range(N_PERM):
        yp = rng.permutation(y)
        m, _ = cv_auc(X, yp, select=select, n_select=n_select,
                      seed=SEED + i)
        out.append(m)
    return np.array(out)


print("\n" + "=" * 82, flush=True)
print("PRE-SPECIFIED MODELS", flush=True)
print(f"{N_SPLITS}-fold x {N_REPEATS} repeats, selection inside training "
      f"folds, {N_PERM}-shuffle null", flush=True)
print("=" * 82, flush=True)

specs = [
    ("PRIMARY    filtered genes, in-fold selection", expr.values, True),
    ("SECONDARY  cNMF program scores", programs.values, False),
    ("BENCHMARK  pb_nrp alone",
     programs[["pb_nrp"]].values if "pb_nrp" in programs.columns else None,
     False),
    ("TECHNICAL  per-cell depth only (THE CONTROL)",
     md[["median_genes_per_cell", "mean_counts_per_cell"]].values, False),
    ("DEPLETION  n_cells alone (biological, not a control)",
     md[["n_cells"]].values, False),
]

results = []
for name, X, sel in specs:
    if X is None:
        print(f"\n{name}\n   SKIPPED (feature missing)", flush=True)
        continue
    mean, sd = cv_auc(X, y, select=sel)
    null = null_dist(X, y, sel)
    emp = (1 + (null >= mean).sum()) / (1 + N_PERM)
    results.append({"model": name.split()[0], "description": name.strip(),
                    "auc_mean": mean, "auc_sd": sd,
                    "null_mean": float(null.mean()),
                    "null_sd": float(null.std()),
                    "null_max": float(null.max()),
                    "empirical_p": float(emp)})
    flag = " *" if emp < 0.05 else ""
    print(f"\n{name}", flush=True)
    print(f"   AUC {mean:.4f} +/- {sd:.4f}", flush=True)
    print(f"   null mean {null.mean():.4f}, sd {null.std():.4f}, "
          f"max {null.max():.4f}", flush=True)
    print(f"   empirical p = {emp:.4f}{flag}", flush=True)

res = pd.DataFrame(results)
res.to_csv(f"{TAB}/aim2b_final_models.csv", index=False)
print(f"\nwrote {TAB}/aim2b_final_models.csv", flush=True)

# ----------------------------------------------------------------------
# stability selection
# ----------------------------------------------------------------------
print("\n" + "=" * 82, flush=True)
print("STABILITY SELECTION on filtered genes", flush=True)
print("attempt 2 gave 5 treated / 25 untreated, the untreated side mostly", flush=True)
print("low-expressed sampling zeros; the filter should shift this", flush=True)
print("=" * 82, flush=True)

_, _, chosen = cv_auc(expr.values, y, select=True, return_genes=True)
names = expr.columns.values
gl = sorted(chosen.items(), key=lambda kv: -kv[1])[:30]
stab = pd.DataFrame([
    {"gene": names[j], "frac_folds": n / (N_SPLITS * N_REPEATS),
     "mean_treated": float(expr.values[y == 1, j].mean()),
     "mean_untreated": float(expr.values[y == 0, j].mean())}
    for j, n in gl])
stab["direction"] = np.where(stab["mean_treated"] > stab["mean_untreated"],
                             "treated", "untreated")
stab.to_csv(f"{TAB}/aim2b_final_stability.csv", index=False)

print(f"\n{'gene':<16s} {'folds':>7s} {'treated':>9s} {'untreated':>10s} "
      f"{'dir':>10s}", flush=True)
print("-" * 56, flush=True)
for _, r in stab.iterrows():
    print(f"{r['gene']:<16s} {r['frac_folds']:>7.2f} "
          f"{r['mean_treated']:>9.3f} {r['mean_untreated']:>10.3f} "
          f"{r['direction']:>10s}", flush=True)
n_tr = int((stab["direction"] == "treated").sum())
print(f"\n  direction split: {n_tr} treated / {len(stab) - n_tr} untreated",
      flush=True)
print(f"  attempt 1: 0/30 treated   attempt 2: 5/25 treated", flush=True)

# do the selected genes overlap the NRP program?
nrp_path = f"{SIG}/nrp_genes.txt"
if os.path.exists(nrp_path):
    with open(nrp_path) as fh:
        nrp = {g.strip() for g in fh if g.strip()}
    hit = stab[stab["gene"].isin(nrp)]
    print(f"\n  NRP-program genes among the top 30: {len(hit)}", flush=True)
    if len(hit):
        print(f"    {', '.join(hit['gene'])}", flush=True)
        print(f"    directions: "
              f"{hit['direction'].value_counts().to_dict()}", flush=True)

# ----------------------------------------------------------------------
print("\n" + "=" * 82, flush=True)
print("DEPTH AND DEPLETION AT PATIENT LEVEL", flush=True)
print("=" * 82, flush=True)
for col in ["median_genes_per_cell", "mean_counts_per_cell", "n_cells"]:
    st = mannwhitneyu(md.loc[md["arm"] == 1, col],
                      md.loc[md["arm"] == 0, col],
                      alternative="two-sided")
    print(f"  {col:<24s} treated {md.loc[md['arm'] == 1, col].median():>10,.0f}"
          f"   untreated {md.loc[md['arm'] == 0, col].median():>10,.0f}"
          f"   p = {st.pvalue:.4f}", flush=True)

print("\n" + "=" * 82, flush=True)
print("READING -- fixed before the run", flush=True)
print("=" * 82, flush=True)
print("""
  TECHNICAL does not clear, PRIMARY does
      -> a real patient-level expression result. Report it with both
         earlier attempts, state that selection was nested and that the
         gene filter was unsupervised.

  TECHNICAL does not clear, PRIMARY does not either, BENCHMARK does
      -> one pre-specified biological feature carries the signal and a
         learned model cannot improve on it at n=38. A legitimate
         finding, consistent with AUC = (delta+1)/2 for Aim 1.

  TECHNICAL clears
      -> per-cell depth alone classifies treatment. No expression result
         from this dataset is interpretable at patient level. Stop and
         report Aim 2b as the leakage demonstration only.

  DEPLETION is reported either way, as biology, not as a control: the
  loss of recoverable malignant cells is a real treatment effect and
  belongs in the results rather than in a baseline.
""", flush=True)
print("DONE -- Aim 2b closed", flush=True)
