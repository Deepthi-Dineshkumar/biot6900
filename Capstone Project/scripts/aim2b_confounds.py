#!/usr/bin/env python
"""
Aim 2b follow-up -- is the classifier learning treatment, or artefact?

Two signals in the Aim 2b output demand a check before any of it is
claimed as biology:

  (1) ALL thirty top SHAP features point toward "untreated". Treated
      malignant cells have median 816 detected genes vs 1,475 untreated,
      so sequencing depth alone is a strong untreated marker and a model
      can classify on dropout rather than on expression. FOS, ID1, IER2
      and HSPA1A ranking high is consistent with that -- immediate-early
      and heat-shock genes are standard depth and dissociation artefacts.

  (2) XIST ranks 14th. XIST encodes SEX, not treatment. GroupKFold
      cannot remove a confound that is a genuine between-patient
      difference.

The tests
---------
  A. DEPTH-ONLY BASELINE. Train the same model on two features --
     detected genes and total counts per cell -- under the same grouped
     CV. If this alone reaches the full model's AUC, the full model has
     demonstrated nothing beyond library depth.
  B. SEX CONFOUND. Infer sex per patient from XIST, cross-tabulate
     against arm, Fisher exact test.
  C. DIRECTION OF THE PROGRAM GENES. Among the top 200 SHAP features,
     do the NRP genes push toward treated or untreated? If NRP genes are
     enriched but all point to untreated, the block 7 result does not
     mean what it appears to mean.
  D. DEPTH-MATCHED RERUN. Downsample every cell's counts to a common
     budget, rebuild features, rerun grouped CV. This is the decisive
     one: it removes the depth difference by construction, so whatever
     AUC survives is not depth.

Run on a compute node.
"""

import os
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import fisher_exact, mannwhitneyu

import scanpy as sc
from sklearn.model_selection import GroupKFold
from sklearn.metrics import roc_auc_score
import xgboost as xgb

BASE = "/scratch/dineshkumar.de/pdac-atlas"
H5AD = f"{BASE}/raw/hwang/geo/GSE202051_totaldata-final-toshare.h5ad"
SIG = f"{BASE}/raw/signatures"
TAB = f"{BASE}/results/tables"
FIG = f"{BASE}/results/figures"

PATIENT = "pid"
CELLTYPE = "Level 2 Annotation"
TREATMENT = "treatment_status"
UNTREATED_LABEL = "Untreated"
MALIGNANT = "Malignant"

N_HVG = 2000
N_FOLDS = 5
MIN_CELLS = 20
SEED = 0

rng = np.random.default_rng(SEED)
np.random.seed(SEED)


def model(pw):
    return xgb.XGBClassifier(
        n_estimators=300, max_depth=5, learning_rate=0.08,
        subsample=0.8, colsample_bytree=0.5, reg_lambda=2.0,
        min_child_weight=5, scale_pos_weight=pw, tree_method="hist",
        n_jobs=-1, random_state=SEED, eval_metric="logloss")


def grouped_cv(X, y, groups, label):
    oof = np.zeros(len(y))
    for tr, te in GroupKFold(n_splits=N_FOLDS).split(X, y, groups):
        if len(np.unique(y[tr])) < 2 or len(np.unique(y[te])) < 2:
            continue
        pw = float((y[tr] == 0).sum() / max((y[tr] == 1).sum(), 1))
        m = model(pw)
        m.fit(X[tr], y[tr])
        oof[te] = m.predict_proba(X[te])[:, 1]
    cell_auc = roc_auc_score(y, oof)
    d = pd.DataFrame({"pid": groups, "p": oof, "y": y}).groupby("pid").agg(
        mean_p=("p", "mean"), arm=("y", "first"))
    pat_auc = roc_auc_score(d["arm"], d["mean_p"])
    _, pv = mannwhitneyu(d.loc[d["arm"] == 1, "mean_p"],
                         d.loc[d["arm"] == 0, "mean_p"],
                         alternative="two-sided")
    print(f"  {label:<34s} cell AUC {cell_auc:.4f}   "
          f"patient AUC {pat_auc:.4f}   (MW p={pv:.4g})", flush=True)
    return {"model": label, "cell_auc": float(cell_auc),
            "patient_auc": float(pat_auc), "mw_p": float(pv)}


print("loading...", flush=True)
adata = sc.read_h5ad(H5AD)
adata = adata[adata.obs[CELLTYPE] == MALIGNANT].copy()
adata.obs["arm"] = np.where(
    adata.obs[TREATMENT].astype(str) == UNTREATED_LABEL, 0, 1)
cnt = adata.obs[PATIENT].value_counts()
adata = adata[adata.obs[PATIENT].isin(cnt[cnt >= MIN_CELLS].index)].copy()

y = adata.obs["arm"].values.astype(int)
groups = adata.obs[PATIENT].astype(str).values
C = adata.layers["counts"]
C = C.tocsr() if sp.issparse(C) else sp.csr_matrix(C)

n_genes = np.asarray((C != 0).sum(axis=1)).ravel().astype(np.float32)
n_counts = np.asarray(C.sum(axis=1)).ravel().astype(np.float32)
print(f"  {adata.n_obs:,} cells, {len(np.unique(groups))} patients",
      flush=True)
print(f"  median genes/cell  treated {np.median(n_genes[y == 1]):.0f}  "
      f"untreated {np.median(n_genes[y == 0]):.0f}", flush=True)

results = []

# ----------------------------------------------------------------------
print("\n" + "=" * 80, flush=True)
print("A. DEPTH-ONLY BASELINE (two features: n_genes, n_counts)", flush=True)
print("   full HVG model for reference: cell 0.6861, patient 0.8361", flush=True)
print("=" * 80, flush=True)
Xd = np.column_stack([n_genes, n_counts])
results.append(grouped_cv(Xd, y, groups, "depth only (2 features)"))

# ----------------------------------------------------------------------
print("\n" + "=" * 80, flush=True)
print("B. SEX CONFOUND -- XIST by arm", flush=True)
print("=" * 80, flush=True)
if "XIST" in adata.var_names:
    j = int(np.where(adata.var_names == "XIST")[0][0])
    xist = np.asarray(adata.X[:, j].todense()).ravel() \
        if sp.issparse(adata.X) else np.asarray(adata.X[:, j]).ravel()
    pat = pd.DataFrame({"pid": groups, "xist": xist, "arm": y}).groupby(
        "pid").agg(mean_xist=("xist", "mean"), arm=("arm", "first"))
    # bimodal by construction: female patients express XIST, male do not
    thresh = 0.1
    pat["inferred_sex"] = np.where(pat["mean_xist"] > thresh, "F", "M")
    tab = pd.crosstab(pat["inferred_sex"], pat["arm"])
    tab.columns = ["untreated", "treated"]
    print(f"\n  XIST threshold {thresh} on mean log-norm expression\n")
    print(tab.to_string(), flush=True)
    if tab.shape == (2, 2):
        odds, p = fisher_exact(tab.values)
        print(f"\n  Fisher exact: odds ratio {odds:.3f}, p = {p:.4f}",
              flush=True)
        if p < 0.1:
            print("  -> sex composition DIFFERS between arms. XIST in the", flush=True)
            print("     top features is a demographic confound, not biology.", flush=True)
        else:
            print("  -> sex is balanced across arms. XIST ranking high is", flush=True)
            print("     then patient-identity noise, still not treatment.", flush=True)
    pat.to_csv(f"{TAB}/aim2b_sex_check.csv")
else:
    print("  XIST not in var_names", flush=True)

# ----------------------------------------------------------------------
print("\n" + "=" * 80, flush=True)
print("C. DIRECTION OF PROGRAM GENES AMONG TOP SHAP FEATURES", flush=True)
print("=" * 80, flush=True)
fi_path = f"{TAB}/aim2b_feature_importance.csv"
if os.path.exists(fi_path):
    fi = pd.read_csv(fi_path)
    top = fi.head(200)
    for name in ["nrp", "tnf_nfkb", "interferon", "classical"]:
        p = f"{SIG}/{name}_genes.txt"
        if not os.path.exists(p):
            continue
        with open(p) as fh:
            prog = {g.strip() for g in fh if g.strip()}
        hit = top[top["gene"].isin(prog)]
        if not len(hit):
            continue
        n_tr = int((hit["signed"] > 0).sum())
        n_un = int((hit["signed"] < 0).sum())
        print(f"\n  {name}: {len(hit)} of the top 200", flush=True)
        print(f"    toward treated:   {n_tr}", flush=True)
        print(f"    toward untreated: {n_un}", flush=True)
        print(f"    genes: {', '.join(hit['gene'].head(12))}", flush=True)
else:
    print(f"  {fi_path} not found", flush=True)

# ----------------------------------------------------------------------
print("\n" + "=" * 80, flush=True)
print("D. DEPTH-MATCHED RERUN (the decisive test)", flush=True)
print("   every cell downsampled to a common count budget, so the", flush=True)
print("   depth difference between arms is removed by construction", flush=True)
print("=" * 80, flush=True)

budget = int(np.percentile(n_counts, 10))
print(f"\n  downsampling every cell to {budget:,} counts "
      f"(10th percentile)", flush=True)
keep = n_counts >= budget
print(f"  cells retained: {keep.sum():,} of {len(keep):,}", flush=True)

sub = adata[keep].copy()
sub.X = sub.layers["counts"].copy()
sc.pp.downsample_counts(sub, counts_per_cell=budget, random_state=SEED)
y2 = y[keep]
g2 = groups[keep]
print(f"  patients retained: {len(np.unique(g2))} "
      f"({len(np.unique(g2[y2 == 1]))} treated, "
      f"{len(np.unique(g2[y2 == 0]))} untreated)", flush=True)

post = np.asarray((sub.X != 0).sum(axis=1)).ravel()
print(f"  post-downsample median genes/cell  "
      f"treated {np.median(post[y2 == 1]):.0f}  "
      f"untreated {np.median(post[y2 == 0]):.0f}", flush=True)

sc.pp.normalize_total(sub, target_sum=1e4)
sc.pp.log1p(sub)
sc.pp.highly_variable_genes(sub, n_top_genes=N_HVG, flavor="seurat")
sub = sub[:, sub.var["highly_variable"]].copy()
X2 = np.asarray(sub.X.todense()) if sp.issparse(sub.X) else np.asarray(sub.X)
X2 = X2.astype(np.float32)

print("", flush=True)
results.append(grouped_cv(X2, y2, g2, "depth-matched HVG model"))

# depth-only on the matched data -- should now be near chance
nd = np.column_stack([post.astype(np.float32),
                      np.asarray(sub.X.sum(axis=1)).ravel().astype(np.float32)])
results.append(grouped_cv(nd, y2, g2, "depth only, after matching"))

out = pd.DataFrame(results)
out.to_csv(f"{TAB}/aim2b_confound_checks.csv", index=False)
print(f"\nwrote {TAB}/aim2b_confound_checks.csv", flush=True)

print("\n" + "=" * 80, flush=True)
print("READING", flush=True)
print("=" * 80, flush=True)
print("""
  If depth-only reaches ~0.69 cell / ~0.84 patient, the Aim 2b
  classifier demonstrated library depth and nothing else, and block 7's
  program enrichment has to be re-examined -- depth correlates with
  cell state, so program genes can be recovered without any treatment
  signal.

  If depth-only is near chance AND the depth-matched model keeps most of
  its AUC, the result is biological and the SHAP direction simply
  reflects that untreated cells are the majority, better-sequenced
  class.

  Anything in between is partial confounding: report the depth-matched
  AUC as the headline and state the unmatched one alongside it.
""", flush=True)
print("DONE -- confound checks complete", flush=True)
