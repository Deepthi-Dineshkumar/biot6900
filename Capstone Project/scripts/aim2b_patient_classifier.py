#!/usr/bin/env python
"""
Aim 2b, second attempt -- classification at PATIENT level on pseudobulk.

Why a second attempt is legitimate
----------------------------------
The first attempt classified CELLS. In this dataset cell-level
estimators are depth-driven: at matched depth, detected-genes alone beat
a 2,000-gene expression model (patient AUC 0.8417 vs 0.7917), and the
expression model sat inside its own permutation null (max 0.8361 under
shuffled labels vs 0.7917 observed, p = 0.095). That is a design fault,
not a biological finding -- and it is the same fault Aims 1 and 3
avoided by using pseudobulk, which makes depth a property of the patient
rather than of the estimator.

This is one pre-specified redesign, not a search. Everything below was
fixed before the script was run:

  PRIMARY    gene-level pseudobulk, feature selection INSIDE each
             training fold, L2 logistic regression
  SECONDARY  the 18 cNMF program scores as features (18 dimensions
             instead of thousands)
  BENCHMARK  pb_nrp alone -- one pre-specified feature, no learning

All three get the same cross-validation and their own permutation null.
All three are reported whatever they show. If the primary is null, that
is the answer and the analysis stops.

Guards against the optimism that sank attempt 1
-----------------------------------------------
  * NESTED selection. Genes are chosen using training folds only. With
    38 samples, selecting on all the data before CV is the single
    easiest way to manufacture a good AUC.
  * PERMUTATION NULL with 100 shuffles (p floor 0.0099), run through the
    identical pipeline including the in-fold selection.
  * DEPTH BASELINE at patient level. If patient-level depth features
    classify, pseudobulk has not solved the problem either.
  * REPEATED CV, not a single split: a single 5-fold split of 38
    samples is close to a coin toss.
"""

import os
import warnings
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import mannwhitneyu

# sklearn 1.8 deprecated the explicit `penalty` argument; L2 is the
# default, so it is simply omitted below. This also silences the
# convergence chatter from ~40,000 fits, which would otherwise bury the
# results in the log.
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
FIG = f"{BASE}/results/figures"

PATIENT, CELLTYPE = "pid", "Level 2 Annotation"
TREATMENT, UNTREATED_LABEL = "treatment_status", "Untreated"
MALIGNANT = "Malignant"
MIN_CELLS = 20
N_SELECT = 1000          # genes kept inside each training fold
N_SPLITS, N_REPEATS = 5, 20
N_PERM = 100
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
cpm = M / M.sum(axis=1, keepdims=True) * 1e6
expr = pd.DataFrame(np.log2(cpm + 1), index=idx, columns=a.var_names)
md = pd.DataFrame(meta).set_index("pid")
y = md["arm"].values.astype(int)

print(f"  {len(idx)} patients ({int(y.sum())} treated, "
      f"{int((1 - y).sum())} untreated)", flush=True)

# drop genes absent from most patients -- unsupervised, label never used
detected = (expr > 0).mean(axis=0)
expr = expr.loc[:, detected >= 0.2]
print(f"  {expr.shape[1]:,} genes retained (detected in >=20% of patients)",
      flush=True)
expr.to_csv(f"{TAB}/aim2b_patient_pseudobulk.csv")

# ----------------------------------------------------------------------
# cNMF program scores (secondary feature set)
# ----------------------------------------------------------------------
import glob
pb = sc.AnnData(X=expr.values.copy(),
                var=pd.DataFrame(index=expr.columns))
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
print(f"  {len(prog_cols)} program scores: "
      f"{[c.replace('pb_', '') for c in prog_cols]}", flush=True)
programs.to_csv(f"{TAB}/aim2b_patient_programs.csv")


# ----------------------------------------------------------------------
# cross-validation with IN-FOLD feature selection
# ----------------------------------------------------------------------
def cv_auc(X, y, select=True, n_select=N_SELECT, seed=SEED,
           return_genes=False):
    """Repeated stratified CV. Feature selection happens inside each
    training fold, never on the full matrix."""
    X = np.asarray(X, dtype=float)
    rskf = RepeatedStratifiedKFold(n_splits=N_SPLITS, n_repeats=N_REPEATS,
                                   random_state=seed)
    aucs, chosen = [], {}
    for tr, te in rskf.split(X, y):
        Xtr, Xte = X[tr], X[te]
        if select and Xtr.shape[1] > n_select:
            # supervised selection -- so it MUST be inside the fold
            t = np.abs(Xtr[y[tr] == 1].mean(0) - Xtr[y[tr] == 0].mean(0)) / \
                (Xtr.std(0) + 1e-8)
            top = np.argsort(t)[::-1][:n_select]
            Xtr, Xte = Xtr[:, top], Xte[:, top]
            if return_genes:
                for j in top[:50]:
                    chosen[j] = chosen.get(j, 0) + 1
        sc_ = StandardScaler().fit(Xtr)
        clf = LogisticRegression(C=0.1, max_iter=5000,
                                 class_weight="balanced")
        clf.fit(sc_.transform(Xtr), y[tr])
        p = clf.predict_proba(sc_.transform(Xte))[:, 1]
        if len(np.unique(y[te])) == 2:
            aucs.append(roc_auc_score(y[te], p))
    return (float(np.mean(aucs)), float(np.std(aucs)), chosen) \
        if return_genes else (float(np.mean(aucs)), float(np.std(aucs)))


def permute_null(X, y, select, n_perm=N_PERM, n_select=N_SELECT):
    null = []
    for i in range(n_perm):
        yp = rng.permutation(y)
        m, _ = cv_auc(X, yp, select=select, n_select=n_select, seed=SEED + i)
        null.append(m)
    return np.array(null)


print("\n" + "=" * 80, flush=True)
print("PRE-SPECIFIED MODELS", flush=True)
print(f"{N_SPLITS}-fold x {N_REPEATS} repeats; selection inside training "
      f"folds; {N_PERM}-shuffle null", flush=True)
print("=" * 80, flush=True)

specs = [
    ("PRIMARY   genes (in-fold selection)", expr.values, True, N_SELECT),
    ("SECONDARY cNMF program scores", programs.values, False, None),
    ("BENCHMARK pb_nrp alone", programs[["pb_nrp"]].values
     if "pb_nrp" in programs.columns else None, False, None),
    ("BASELINE  patient depth features",
     md[["median_genes_per_cell", "total_counts", "n_cells"]].values,
     False, None),
]

results = []
for name, X, sel, ns in specs:
    if X is None:
        print(f"{name:<38s} SKIPPED (feature missing)", flush=True)
        continue
    mean, sd = cv_auc(X, y, select=sel, n_select=ns or N_SELECT)
    null = permute_null(X, y, sel, n_select=ns or N_SELECT)
    emp = (1 + (null >= mean).sum()) / (1 + len(null))
    results.append({"model": name.split("  ")[0].strip(),
                    "description": name,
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
    print(f"   empirical p = {emp:.4f}  (floor {1 / (1 + N_PERM):.4f})"
          f"{flag}", flush=True)

res = pd.DataFrame(results)
res.to_csv(f"{TAB}/aim2b_patient_classifier.csv", index=False)
print(f"\nwrote {TAB}/aim2b_patient_classifier.csv", flush=True)

# ----------------------------------------------------------------------
# stability selection -- which genes are chosen repeatedly
# ----------------------------------------------------------------------
print("\n" + "=" * 80, flush=True)
print("STABILITY SELECTION -- genes chosen most often across folds",
      flush=True)
print("replaces SHAP: shows what the model uses WITHOUT fitting on all data",
      flush=True)
print("=" * 80, flush=True)
_, _, chosen = cv_auc(expr.values, y, select=True, return_genes=True)
if chosen:
    gl = sorted(chosen.items(), key=lambda kv: -kv[1])[:30]
    names = expr.columns.values
    stab = pd.DataFrame([
        {"gene": names[j], "times_selected": n,
         "frac_folds": n / (N_SPLITS * N_REPEATS),
         "mean_treated": float(expr.values[y == 1, j].mean()),
         "mean_untreated": float(expr.values[y == 0, j].mean())}
        for j, n in gl])
    stab["direction"] = np.where(
        stab["mean_treated"] > stab["mean_untreated"], "treated", "untreated")
    stab.to_csv(f"{TAB}/aim2b_stability_selection.csv", index=False)
    print(f"\n{'gene':<14s} {'folds':>7s} {'treated':>9s} {'untreated':>10s} "
          f"{'dir':>10s}", flush=True)
    print("-" * 54, flush=True)
    for _, r in stab.iterrows():
        print(f"{r['gene']:<14s} {r['frac_folds']:>7.2f} "
              f"{r['mean_treated']:>9.3f} {r['mean_untreated']:>10.3f} "
              f"{r['direction']:>10s}", flush=True)
    n_tr = int((stab["direction"] == "treated").sum())
    print(f"\n  direction split: {n_tr} treated / "
          f"{len(stab) - n_tr} untreated", flush=True)
    print("  (attempt 1 gave 30/30 untreated -- the dropout signature)",
          flush=True)

# ----------------------------------------------------------------------
# did pseudobulk actually remove the depth confound?
# ----------------------------------------------------------------------
print("\n" + "=" * 80, flush=True)
print("DEPTH CHECK AT PATIENT LEVEL", flush=True)
print("=" * 80, flush=True)
d = compare = mannwhitneyu(
    md.loc[md["arm"] == 1, "median_genes_per_cell"],
    md.loc[md["arm"] == 0, "median_genes_per_cell"],
    alternative="two-sided")
print(f"  median genes/cell treated vs untreated: p = {d.pvalue:.4f}",
      flush=True)
base = res[res["description"].str.startswith("BASELINE")]
if len(base):
    print(f"  depth-feature classifier AUC {base.iloc[0]['auc_mean']:.4f} "
          f"(p = {base.iloc[0]['empirical_p']:.4f})", flush=True)
    print("  near chance here means pseudobulk removed the confound that",
          flush=True)
    print("  sank the cell-level attempt.", flush=True)

print("\n" + "=" * 80, flush=True)
print("READING -- decided before the run", flush=True)
print("=" * 80, flush=True)
print("""
  PRIMARY clears its null (p < 0.05) and BASELINE does not
      -> a real patient-level result. Report it with attempt 1
         alongside, and state that selection was nested.

  PRIMARY fails but BENCHMARK (pb_nrp alone) clears its null
      -> prior knowledge beats learning at n=38. This is a finding in
         its own right and consistent with AUC = (delta+1)/2 for Aim 1.

  BASELINE clears its null
      -> pseudobulk did not remove the depth confound. Nothing here is
         interpretable; stop.

  Everything null
      -> 38 patients cannot support a learned classifier. Report both
         attempts and stop. Aim 2b stands on the leakage demonstration.
""", flush=True)
print("DONE", flush=True)
