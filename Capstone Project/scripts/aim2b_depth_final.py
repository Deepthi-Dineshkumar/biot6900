#!/usr/bin/env python
"""
Aim 2b final check -- does ANY signal survive depth matching?

Fixes a bug in aim2b_confounds.py: its "depth only, after matching" row
built its second feature from sub.X AFTER normalize_total and log1p, so
that feature was total log-normalised HVG expression -- a biological
quantity -- not library size. That row is void.

Here the depth features are taken from RAW downsampled counts, before
any normalisation, and the question is posed cleanly:

  after every cell carries the same count budget, is a 2,000-gene
  expression model better than transcriptome complexity alone, and is
  either better than chance given only 38 patients?

Three models on identical depth-matched cells and identical folds:
  1. n_genes alone (complexity at fixed depth)
  2. HVG expression (2,000 genes)
  3. HVG expression + n_genes

plus a PATIENT-LEVEL permutation null, which aim2b never had -- the
earlier null was computed on cell-level AUC, and the patient-level AUC
is the number being quoted.
"""

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import mannwhitneyu

import scanpy as sc
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score
import xgboost as xgb

BASE = "/scratch/dineshkumar.de/pdac-atlas"
H5AD = f"{BASE}/raw/hwang/geo/GSE202051_totaldata-final-toshare.h5ad"
TAB = f"{BASE}/results/tables"

PATIENT, CELLTYPE = "pid", "Level 2 Annotation"
TREATMENT, UNTREATED_LABEL = "treatment_status", "Untreated"
MALIGNANT = "Malignant"
N_HVG, N_FOLDS, MIN_CELLS, SEED = 2000, 5, 20, 0
N_PERM = 20

rng = np.random.default_rng(SEED)
np.random.seed(SEED)


def model(pw):
    return xgb.XGBClassifier(
        n_estimators=300, max_depth=5, learning_rate=0.08, subsample=0.8,
        colsample_bytree=0.5, reg_lambda=2.0, min_child_weight=5,
        scale_pos_weight=pw, tree_method="hist", n_jobs=-1,
        random_state=SEED, eval_metric="logloss")


def cv(X, y, groups):
    oof = np.zeros(len(y))
    for tr, te in GroupKFold(n_splits=N_FOLDS).split(X, y, groups):
        if len(np.unique(y[tr])) < 2 or len(np.unique(y[te])) < 2:
            continue
        pw = float((y[tr] == 0).sum() / max((y[tr] == 1).sum(), 1))
        m = model(pw)
        m.fit(X[tr], y[tr])
        oof[te] = m.predict_proba(X[te])[:, 1]
    cell = roc_auc_score(y, oof)
    d = pd.DataFrame({"g": groups, "p": oof, "y": y}).groupby("g").agg(
        mean_p=("p", "mean"), arm=("y", "first"))
    pat = roc_auc_score(d["arm"], d["mean_p"])
    _, pv = mannwhitneyu(d.loc[d["arm"] == 1, "mean_p"],
                         d.loc[d["arm"] == 0, "mean_p"],
                         alternative="two-sided")
    return cell, pat, pv


print("loading...", flush=True)
a = sc.read_h5ad(H5AD)
a = a[a.obs[CELLTYPE] == MALIGNANT].copy()
a.obs["arm"] = np.where(a.obs[TREATMENT].astype(str) == UNTREATED_LABEL, 0, 1)
c = a.obs[PATIENT].value_counts()
a = a[a.obs[PATIENT].isin(c[c >= MIN_CELLS].index)].copy()

C = a.layers["counts"]
C = C.tocsr() if sp.issparse(C) else sp.csr_matrix(C)
n_counts = np.asarray(C.sum(axis=1)).ravel()

budget = int(np.percentile(n_counts, 10))
keep = n_counts >= budget
print(f"  downsampling to {budget:,} counts; "
      f"{keep.sum():,}/{len(keep):,} cells retained", flush=True)

sub = a[keep].copy()
sub.X = sub.layers["counts"].copy()
sc.pp.downsample_counts(sub, counts_per_cell=budget, random_state=SEED)

y = sub.obs["arm"].values.astype(int)
groups = sub.obs[PATIENT].astype(str).values

# depth features from RAW downsampled counts, before any normalisation
raw = sub.X.tocsr() if sp.issparse(sub.X) else sp.csr_matrix(sub.X)
ngenes = np.asarray((raw != 0).sum(axis=1)).ravel().astype(np.float32)
ncounts = np.asarray(raw.sum(axis=1)).ravel().astype(np.float32)
print(f"  post-match median genes/cell  treated {np.median(ngenes[y == 1]):.0f}"
      f"  untreated {np.median(ngenes[y == 0]):.0f}", flush=True)
print(f"  post-match counts/cell: min {ncounts.min():.0f} "
      f"max {ncounts.max():.0f}  (should be constant)", flush=True)

sc.pp.normalize_total(sub, target_sum=1e4)
sc.pp.log1p(sub)
sc.pp.highly_variable_genes(sub, n_top_genes=N_HVG, flavor="seurat")
hv = sub[:, sub.var["highly_variable"]].copy()
X = np.asarray(hv.X.todense()) if sp.issparse(hv.X) else np.asarray(hv.X)
X = X.astype(np.float32)

print("\n" + "=" * 78, flush=True)
print("DEPTH-MATCHED MODELS (identical cells, identical folds)", flush=True)
print("=" * 78, flush=True)
print(f"{'model':<34s} {'cell AUC':>9s} {'patient AUC':>12s} {'MW p':>10s}",
      flush=True)
print("-" * 68, flush=True)

res = []
for name, M in [("n_genes alone (1 feature)", ngenes.reshape(-1, 1)),
                ("HVG expression (2,000)", X),
                ("HVG + n_genes", np.column_stack([X, ngenes]))]:
    ce, pa, pv = cv(M, y, groups)
    res.append({"model": name, "cell_auc": ce, "patient_auc": pa,
                "mw_p": pv})
    print(f"{name:<34s} {ce:>9.4f} {pa:>12.4f} {pv:>10.4g}", flush=True)

obs_pat = res[1]["patient_auc"]

# ----------------------------------------------------------------------
print("\n" + "=" * 78, flush=True)
print(f"PATIENT-LEVEL PERMUTATION NULL ({N_PERM} shuffles)", flush=True)
print("the null aim2b reported was for CELL-level AUC; the number being",
      flush=True)
print("quoted is patient-level, so it needs its own null", flush=True)
print("=" * 78, flush=True)

pat_arm = pd.Series(y, index=groups).groupby(level=0).first()
pids, lab = pat_arm.index.values, pat_arm.values
null = []
for i in range(N_PERM):
    mp = dict(zip(pids, rng.permutation(lab)))
    yp = np.array([mp[g] for g in groups], dtype=int)
    _, pa, _ = cv(X, yp, groups)
    null.append(pa)
    print(f"  permutation {i + 1:>2}: patient AUC {pa:.4f}", flush=True)

null = np.array(null)
emp = (1 + (null >= obs_pat).sum()) / (1 + N_PERM)
print(f"\n  null patient AUC: mean {null.mean():.4f}, sd {null.std():.4f}, "
      f"max {null.max():.4f}", flush=True)
print(f"  observed:         {obs_pat:.4f}", flush=True)
print(f"  empirical p = {emp:.4f}  (floor {1 / (1 + N_PERM):.4f})",
      flush=True)

out = pd.DataFrame(res)
out["null_mean"] = null.mean()
out["null_max"] = null.max()
out.loc[1, "empirical_p_patient"] = emp
out.to_csv(f"{TAB}/aim2b_depth_final.csv", index=False)
print(f"\nwrote {TAB}/aim2b_depth_final.csv", flush=True)

print("\n" + "=" * 78, flush=True)
print("READING", flush=True)
print("=" * 78, flush=True)
print("""
  HVG model beats n_genes alone AND clears the permutation null
      -> there is expression signal beyond depth. Quote the
         depth-matched patient AUC, note the unmatched one.

  HVG model is no better than n_genes alone
      -> the classifier measures transcriptome complexity. Aim 2b is a
         methods result only: the leakage demonstration plus the
         demonstration that apparent treated/untreated classification in
         this dataset is technical. Block 7 stays retracted.

  Observed patient AUC inside the null spread
      -> 0.775 was optimism from 38 patients. Report the leakage
         demonstration and nothing else.
""", flush=True)
print("DONE", flush=True)
