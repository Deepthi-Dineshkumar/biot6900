#!/usr/bin/env python
"""
Aim 2b -- supervised classification of malignant cells as treated vs
untreated, with patient-grouped cross-validation.

Why this task and not another
-----------------------------
The label (treatment exposure) is CLINICAL. It is not derived from
expression, so the task is not circular -- unlike classifying cells by a
program score, where the features and the label come from the same
matrix. That means the genes the model relies on are an INDEPENDENT read
on which transcriptional state marks a treated tumour, answerable
against Aims 1 and 2 without reusing their machinery.

The leakage problem, which is the point of the exercise
-------------------------------------------------------
Cells from one patient are not independent observations. A model given
cells from patient T7 in both training and test folds can memorise that
patient's individual expression quirks -- batch, ambient RNA, clone
structure -- and recover the label from identity alone, without learning
anything about treatment. Ordinary k-fold cross-validation permits
exactly that, and inflates the score badly.

GroupKFold keeps every cell from a patient inside a single fold, so the
model is always tested on patients it has never seen. This script runs
BOTH and reports the gap, because the size of that gap is the evidence
that the grouped number is the trustworthy one.

Three further controls
----------------------
  1. LABEL PERMUTATION. Treatment labels are shuffled AT PATIENT LEVEL
     and the whole grouped CV is rerun, repeatedly. This gives an
     empirical null for the AUC. Chance is not 0.5 here -- classes are
     imbalanced and patients are few -- so the null has to be measured
     rather than assumed.
  2. LEARNING CURVE over PATIENTS, not cells. Adding more cells from the
     same patients adds almost no information; adding patients does. A
     curve that is still climbing at 38 patients says the limit is
     cohort size, not method.
  3. PATIENT-LEVEL AUC. Cell-level AUC over 64,000 cells is not an
     honest headline when the effective sample is 38 patients. Mean
     predicted probability per patient, scored against the patient's
     true arm, is the number that should be quoted.

Feature selection is unsupervised (highly variable genes, labels never
consulted), so it does not leak the outcome.

Run on a compute node via sbatch.
"""

import os
import glob
import json
import warnings
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import hypergeom, mannwhitneyu

warnings.filterwarnings("ignore")

import scanpy as sc
from sklearn.model_selection import GroupKFold, StratifiedKFold
from sklearn.metrics import roc_auc_score, average_precision_score
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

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
N_PERM = 10
MIN_CELLS = 20
SEED = 0

rng = np.random.default_rng(SEED)
np.random.seed(SEED)
os.makedirs(TAB, exist_ok=True)
os.makedirs(FIG, exist_ok=True)


def bh(pvals):
    p = np.asarray(pvals, dtype=float)
    n = p.size
    if n == 0:
        return np.array([])
    order = np.argsort(p)
    q = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[order] = np.clip(q, 0, 1)
    return out


assert np.allclose(bh([0.01, 0.015, 0.03, 0.3]), [0.03, 0.03, 0.04, 0.3])
print("BH implementation check passed", flush=True)

# ----------------------------------------------------------------------
# model backend
# ----------------------------------------------------------------------
try:
    import xgboost as xgb
    HAVE_XGB = True
    print(f"xgboost {xgb.__version__}", flush=True)
except ImportError:
    from sklearn.ensemble import HistGradientBoostingClassifier
    HAVE_XGB = False
    print("xgboost not available -- falling back to "
          "HistGradientBoostingClassifier", flush=True)

try:
    import shap
    HAVE_SHAP = True
    print(f"shap {shap.__version__}", flush=True)
except ImportError:
    HAVE_SHAP = False
    print("shap not available -- will use permutation importance", flush=True)


def make_model(pos_weight=1.0):
    if HAVE_XGB:
        return xgb.XGBClassifier(
            n_estimators=300, max_depth=5, learning_rate=0.08,
            subsample=0.8, colsample_bytree=0.5,
            reg_lambda=2.0, min_child_weight=5,
            scale_pos_weight=pos_weight,
            tree_method="hist", n_jobs=-1,
            random_state=SEED, eval_metric="logloss",
        )
    from sklearn.ensemble import HistGradientBoostingClassifier
    return HistGradientBoostingClassifier(
        max_iter=300, max_depth=5, learning_rate=0.08,
        random_state=SEED)


# ----------------------------------------------------------------------
# data
# ----------------------------------------------------------------------
print("\nloading...", flush=True)
adata = sc.read_h5ad(H5AD)
adata = adata[adata.obs[CELLTYPE] == MALIGNANT].copy()
print(f"  {adata.n_obs:,} malignant cells", flush=True)

adata.obs["arm"] = np.where(
    adata.obs[TREATMENT].astype(str) == UNTREATED_LABEL, 0, 1)

counts = adata.obs[PATIENT].value_counts()
keep = counts[counts >= MIN_CELLS].index
adata = adata[adata.obs[PATIENT].isin(keep)].copy()

pat_arm = adata.obs.groupby(PATIENT, observed=True)["arm"].first()
print(f"  {adata.n_obs:,} cells from {len(pat_arm)} patients "
      f"({int((pat_arm == 1).sum())} treated, "
      f"{int((pat_arm == 0).sum())} untreated)", flush=True)
print(f"  cell balance: {int((adata.obs['arm'] == 1).sum()):,} treated, "
      f"{int((adata.obs['arm'] == 0).sum()):,} untreated", flush=True)

# unsupervised feature selection -- labels never consulted
print(f"\nselecting {N_HVG} highly variable genes (unsupervised)...",
      flush=True)
sc.pp.highly_variable_genes(adata, n_top_genes=N_HVG, flavor="seurat")
hvg = adata.var_names[adata.var["highly_variable"]].tolist()
adata = adata[:, hvg].copy()

X = adata.X
X = np.asarray(X.todense()) if sp.issparse(X) else np.asarray(X)
X = X.astype(np.float32)
y = adata.obs["arm"].values.astype(int)
groups = adata.obs[PATIENT].astype(str).values
genes = np.array(hvg)
print(f"  feature matrix {X.shape}", flush=True)

pos_weight = float((y == 0).sum() / max((y == 1).sum(), 1))
print(f"  scale_pos_weight = {pos_weight:.3f}", flush=True)


# ----------------------------------------------------------------------
# cross-validation
# ----------------------------------------------------------------------
def run_cv(X, y, groups, grouped=True, seed=SEED, verbose=True):
    """Out-of-fold probabilities. grouped=True keeps patients intact."""
    oof = np.zeros(len(y), dtype=float)
    if grouped:
        splitter = GroupKFold(n_splits=N_FOLDS)
        splits = splitter.split(X, y, groups)
    else:
        splitter = StratifiedKFold(n_splits=N_FOLDS, shuffle=True,
                                   random_state=seed)
        splits = splitter.split(X, y)

    fold_auc = []
    for k, (tr, te) in enumerate(splits, 1):
        if len(np.unique(y[tr])) < 2 or len(np.unique(y[te])) < 2:
            if verbose:
                print(f"    fold {k}: skipped (single class)", flush=True)
            continue
        pw = float((y[tr] == 0).sum() / max((y[tr] == 1).sum(), 1))
        m = make_model(pw)
        m.fit(X[tr], y[tr])
        p = m.predict_proba(X[te])[:, 1]
        oof[te] = p
        a = roc_auc_score(y[te], p)
        fold_auc.append(a)
        if verbose:
            print(f"    fold {k}: n_test={len(te):>6,}  "
                  f"test patients={len(np.unique(groups[te])):>2}  "
                  f"AUC={a:.4f}", flush=True)
    return oof, fold_auc


print("\n" + "=" * 78, flush=True)
print("1. PATIENT-GROUPED CROSS-VALIDATION (the honest estimate)", flush=True)
print("=" * 78, flush=True)
oof_grouped, fold_auc_grouped = run_cv(X, y, groups, grouped=True)
auc_grouped = roc_auc_score(y, oof_grouped)
ap_grouped = average_precision_score(y, oof_grouped)
print(f"\n  cell-level AUC (grouped): {auc_grouped:.4f}", flush=True)
print(f"  average precision:        {ap_grouped:.4f}", flush=True)
print(f"  per-fold mean +/- sd:     {np.mean(fold_auc_grouped):.4f} "
      f"+/- {np.std(fold_auc_grouped):.4f}", flush=True)

print("\n" + "=" * 78, flush=True)
print("2. NAIVE k-FOLD, IGNORING PATIENT (the leakage demonstration)", flush=True)
print("=" * 78, flush=True)
oof_naive, fold_auc_naive = run_cv(X, y, groups, grouped=False)
auc_naive = roc_auc_score(y, oof_naive)
print(f"\n  cell-level AUC (naive):   {auc_naive:.4f}", flush=True)
print(f"  INFLATION vs grouped:     {auc_naive - auc_grouped:+.4f}", flush=True)
print("\n  The gap is the amount of apparent performance that comes from", flush=True)
print("  recognising patients rather than recognising treatment.", flush=True)

# ----------------------------------------------------------------------
# patient-level AUC -- the number to quote
# ----------------------------------------------------------------------
pat_pred = pd.DataFrame({"pid": groups, "p": oof_grouped,
                         "y": y}).groupby("pid").agg(
    mean_p=("p", "mean"), arm=("y", "first"), n_cells=("p", "size"))
auc_patient = roc_auc_score(pat_pred["arm"], pat_pred["mean_p"])
u, p_pat = mannwhitneyu(pat_pred.loc[pat_pred["arm"] == 1, "mean_p"],
                        pat_pred.loc[pat_pred["arm"] == 0, "mean_p"],
                        alternative="two-sided")
print("\n" + "=" * 78, flush=True)
print("3. PATIENT-LEVEL PERFORMANCE (effective sample = 38, not 64,000)",
      flush=True)
print("=" * 78, flush=True)
print(f"  patient-level AUC: {auc_patient:.4f}   "
      f"(n={len(pat_pred)}, Mann-Whitney p={p_pat:.4g})", flush=True)
pat_pred.to_csv(f"{TAB}/aim2b_patient_predictions.csv")

# ----------------------------------------------------------------------
# 4. label permutation null
# ----------------------------------------------------------------------
print("\n" + "=" * 78, flush=True)
print(f"4. LABEL PERMUTATION NULL ({N_PERM} shuffles, at PATIENT level)",
      flush=True)
print("=" * 78, flush=True)

pids = pat_arm.index.values
true_lab = pat_arm.values
null_auc = []
for i in range(N_PERM):
    perm = rng.permutation(true_lab)
    mapping = dict(zip(pids, perm))
    y_perm = np.array([mapping[g] for g in groups], dtype=int)
    oof_p, _ = run_cv(X, y_perm, groups, grouped=True, verbose=False)
    a = roc_auc_score(y_perm, oof_p)
    null_auc.append(a)
    print(f"  permutation {i + 1:>2}: AUC={a:.4f}", flush=True)

null_auc = np.array(null_auc)
emp_p = (1 + (null_auc >= auc_grouped).sum()) / (1 + len(null_auc))
print(f"\n  null AUC: mean {null_auc.mean():.4f}, "
      f"sd {null_auc.std():.4f}, max {null_auc.max():.4f}", flush=True)
print(f"  observed:  {auc_grouped:.4f}", flush=True)
print(f"  empirical p = {emp_p:.4f}  "
      f"(floor is {1 / (1 + N_PERM):.4f} with {N_PERM} permutations)",
      flush=True)

# ----------------------------------------------------------------------
# 5. learning curve over PATIENTS
# ----------------------------------------------------------------------
print("\n" + "=" * 78, flush=True)
print("5. LEARNING CURVE OVER PATIENTS", flush=True)
print("is the limit the cohort, or the method?", flush=True)
print("=" * 78, flush=True)

curve = []
treated_p = pids[true_lab == 1]
untreated_p = pids[true_lab == 0]
for frac in [0.35, 0.5, 0.65, 0.8, 1.0]:
    nt = max(3, int(round(len(treated_p) * frac)))
    nu = max(3, int(round(len(untreated_p) * frac)))
    aucs = []
    for rep in range(3):
        r = np.random.default_rng(SEED + rep)
        sel = set(r.choice(treated_p, nt, replace=False)) | \
              set(r.choice(untreated_p, nu, replace=False))
        m = np.array([g in sel for g in groups])
        if len(np.unique(y[m])) < 2:
            continue
        oof_s, _ = run_cv(X[m], y[m], groups[m], grouped=True,
                          verbose=False)
        aucs.append(roc_auc_score(y[m], oof_s))
    if aucs:
        curve.append({"frac": frac, "n_patients": nt + nu,
                      "auc_mean": float(np.mean(aucs)),
                      "auc_sd": float(np.std(aucs))})
        print(f"  {nt + nu:>2} patients: AUC "
              f"{np.mean(aucs):.4f} +/- {np.std(aucs):.4f}", flush=True)

curve = pd.DataFrame(curve)
curve.to_csv(f"{TAB}/aim2b_learning_curve.csv", index=False)

# ----------------------------------------------------------------------
# 6. feature attribution
# ----------------------------------------------------------------------
print("\n" + "=" * 78, flush=True)
print("6. FEATURE ATTRIBUTION", flush=True)
print("descriptive of a model fitted on all data -- NOT cross-validated",
      flush=True)
print("=" * 78, flush=True)

final = make_model(pos_weight)
final.fit(X, y)

if HAVE_SHAP and HAVE_XGB:
    n_expl = min(5000, X.shape[0])
    sel = rng.choice(X.shape[0], n_expl, replace=False)
    expl = shap.TreeExplainer(final)
    sv = expl.shap_values(X[sel])
    if isinstance(sv, list):
        sv = sv[1]
    imp = np.abs(sv).mean(axis=0)
    signed = sv.mean(axis=0)
    method = "shap"
else:
    from sklearn.inspection import permutation_importance
    sel = rng.choice(X.shape[0], min(5000, X.shape[0]), replace=False)
    pi = permutation_importance(final, X[sel], y[sel], n_repeats=5,
                                random_state=SEED, scoring="roc_auc",
                                n_jobs=-1)
    imp = pi.importances_mean
    signed = np.zeros_like(imp)
    method = "permutation"

fi = pd.DataFrame({"gene": genes, "importance": imp,
                   "signed": signed}).sort_values("importance",
                                                  ascending=False)
fi["rank"] = np.arange(1, len(fi) + 1)
fi.to_csv(f"{TAB}/aim2b_feature_importance.csv", index=False)
print(f"  method: {method}", flush=True)
print(f"\n  top 30 features:", flush=True)
for _, r in fi.head(30).iterrows():
    d = "treated" if r["signed"] > 0 else "untreated"
    print(f"    {r['rank']:>3.0f}. {r['gene']:<14s} {r['importance']:.5f}"
          f"   -> {d}", flush=True)

# ----------------------------------------------------------------------
# 7. do the learned features recover the NRP program?
# ----------------------------------------------------------------------
print("\n" + "=" * 78, flush=True)
print("7. DO THE LEARNED FEATURES RECOVER THE cNMF PROGRAMS?", flush=True)
print("independent check on Aims 1-2: the model never saw a program score",
      flush=True)
print("=" * 78, flush=True)

TOP_N = 200
top_genes = set(fi.head(TOP_N)["gene"])
universe = set(genes)

rows = []
for path in sorted(glob.glob(f"{SIG}/*_genes.txt")):
    name = os.path.basename(path).replace("_genes.txt", "")
    with open(path) as fh:
        prog = {g.strip() for g in fh if g.strip()}
    prog_in = prog & universe
    if len(prog_in) < 5:
        continue
    k = len(top_genes & prog_in)
    M, n, N = len(universe), len(prog_in), len(top_genes)
    exp = N * n / M
    p = hypergeom.sf(k - 1, M, n, N)
    rows.append({"program": name, "n_in_universe": len(prog_in),
                 "observed": k, "expected": round(exp, 2),
                 "fold": round(k / exp, 2) if exp > 0 else np.nan,
                 "p_raw": float(p)})

ov = pd.DataFrame(rows)
if len(ov):
    ov["q_fdr"] = bh(ov["p_raw"].values)
    ov = ov.sort_values("p_raw")
    ov.to_csv(f"{TAB}/aim2b_program_overlap.csv", index=False)
    print(f"\n{'program':<24s} {'inUniv':>7s} {'obs':>4s} {'exp':>7s} "
          f"{'fold':>6s} {'q':>9s}", flush=True)
    print("-" * 62, flush=True)
    for _, r in ov.iterrows():
        star = " *" if r["q_fdr"] < 0.05 else ""
        print(f"{r['program']:<24s} {r['n_in_universe']:>7.0f} "
              f"{r['observed']:>4.0f} {r['expected']:>7.2f} "
              f"{r['fold']:>6.2f} {r['q_fdr']:>9.4f}{star}", flush=True)

summary = {
    "n_cells": int(X.shape[0]), "n_genes": int(X.shape[1]),
    "n_patients": int(len(pat_arm)),
    "auc_grouped_cell": float(auc_grouped),
    "auc_naive_cell": float(auc_naive),
    "leakage_inflation": float(auc_naive - auc_grouped),
    "auc_patient": float(auc_patient),
    "null_auc_mean": float(null_auc.mean()),
    "null_auc_max": float(null_auc.max()),
    "empirical_p": float(emp_p),
    "attribution_method": method,
}
with open(f"{TAB}/aim2b_summary.json", "w") as fh:
    json.dump(summary, fh, indent=2)
print(f"\nwrote {TAB}/aim2b_summary.json", flush=True)

# ----------------------------------------------------------------------
# 8. plots
# ----------------------------------------------------------------------
print("\nplotting...", flush=True)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

fig, ax = plt.subplots(1, 4, figsize=(17, 4))

ax[0].bar(["grouped\n(honest)", "naive\n(leaky)"],
          [auc_grouped, auc_naive], color=["#4C72B0", "#C44E52"])
ax[0].axhline(0.5, ls="--", c="gray", lw=1)
ax[0].set_ylim(0.4, 1.0)
ax[0].set_ylabel("cell-level AUC")
ax[0].set_title(f"patient leakage inflates AUC\nby "
                f"{auc_naive - auc_grouped:+.3f}", fontsize=9)

ax[1].hist(null_auc, bins=8, color="#AAAAAA", label="permuted labels")
ax[1].axvline(auc_grouped, color="#C44E52", lw=2, label="observed")
ax[1].set_xlabel("AUC")
ax[1].set_title(f"permutation null\nempirical p={emp_p:.3f}", fontsize=9)
ax[1].legend(fontsize=7)

if len(curve):
    ax[2].errorbar(curve["n_patients"], curve["auc_mean"],
                   yerr=curve["auc_sd"], marker="o", capsize=3)
    ax[2].axhline(0.5, ls="--", c="gray", lw=1)
    ax[2].set_xlabel("patients in training set")
    ax[2].set_ylabel("AUC")
    ax[2].set_title("learning curve over patients", fontsize=9)

top = fi.head(15).iloc[::-1]
ax[3].barh(top["gene"], top["importance"], color="#4C72B0")
ax[3].set_xlabel(f"mean |{method}| value")
ax[3].set_title("top features", fontsize=9)
ax[3].tick_params(labelsize=7)

plt.tight_layout()
plt.savefig(f"{FIG}/aim2b_classifier.png", dpi=200)
plt.close()
print(f"wrote {FIG}/aim2b_classifier.png", flush=True)

print("\nDONE -- aim2b complete", flush=True)
