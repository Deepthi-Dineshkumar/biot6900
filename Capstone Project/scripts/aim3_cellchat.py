#!/usr/bin/env python
"""
Aim 3 -- is the IL-1beta circuit stronger in treated tumours than untreated?

Method note for the write-up
----------------------------
CellChat's scoring function (law-of-mass-action LR probability built on the
trimean of expression) run through LIANA+, using CellChatDB as the
interaction resource. Same scoring, same database, Python implementation.

Permutation p-values are deliberately switched OFF (n_perms=None).
CellChat's built-in p-value permutes cell labels WITHIN one sample, so it
answers "is this interaction stronger than chance in this patient" -- a
cell-level question on tens of thousands of cells, which is the same trap
avoided in Aims 1 and 2. The inference here is at PATIENT level:
interaction strength is computed per patient, then compared across
patients with Mann-Whitney + Cliff's delta. That is the level at which
treated and untreated are actually independent.

Controls built in
-----------------
  1. normalised IL-1 score -- IL-1 strength divided by the patient's total
     interaction magnitude, so a global depth/quality difference between
     arms cannot by itself produce the result
  2. specificity panel -- the same test run on unrelated pathways, which
     should NOT separate the arms
  3. downstream response -- TNF-NFkB program score in the RECEIVING
     malignant cells, tested against arm and correlated with IL-1
     strength. Ligand-receptor inference alone cannot show the signal was
     received; this can.

Run on a COMPUTE NODE via sbatch. Saves before it plots.
"""

import os
import sys
import warnings
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import mannwhitneyu, spearmanr

warnings.filterwarnings("ignore")

import scanpy as sc
import anndata as ad
import liana as li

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

MIN_CELLS = 20          # per cell type, per patient
MIN_TYPES = 3           # a patient needs at least this many usable types
SEED = 0

# the 11 cell types present at >=20 cells in >=20 patients (from step 0)
KEEP_TYPES = [
    "Malignant", "CAF", "Ductal", "Vascular", "Pericyte", "myCAF",
    "Macrophage", "Ductal (atypical)", "CD8+ T", "Beta", "Schwann",
]
assert len(KEEP_TYPES) == 11

# pairs the IL-1 hypothesis is actually about, with their support from step 0
FOCUS_PAIRS = [
    ("Macrophage", "Malignant"),   # 19 treated / 13 untreated
    ("CAF", "Malignant"),          # 20 / 17
    ("Vascular", "Malignant"),     # 20 / 18
    ("Pericyte", "Malignant"),     # 18 / 18
]

np.random.seed(SEED)
os.makedirs(TAB, exist_ok=True)
os.makedirs(FIG, exist_ok=True)


# ----------------------------------------------------------------------
# statistics helpers -- same implementations used in Aims 1 and 2
# ----------------------------------------------------------------------
def bh(pvals):
    """Benjamini-Hochberg. Step-up runs from the LARGEST p downward."""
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


_chk = bh([0.01, 0.015, 0.03, 0.3])
assert np.allclose(_chk, [0.03, 0.03, 0.04, 0.3], atol=1e-9), _chk
print("BH implementation check passed", flush=True)


def cliffs_delta(a, b):
    """P(a>b) - P(a<b). Positive = group a is higher."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    if a.size == 0 or b.size == 0:
        return np.nan
    gt = (a[:, None] > b[None, :]).sum()
    lt = (a[:, None] < b[None, :]).sum()
    return (gt - lt) / (a.size * b.size)


def compare(a, b, label):
    """Mann-Whitney + Cliff's delta on two patient-level vectors."""
    a = np.asarray(a, dtype=float)
    b = np.asarray(b, dtype=float)
    a = a[np.isfinite(a)]
    b = b[np.isfinite(b)]
    if a.size < 3 or b.size < 3:
        return {"test": label, "n_treated": a.size, "n_untreated": b.size,
                "median_treated": np.nan, "median_untreated": np.nan,
                "p_raw": np.nan, "delta": np.nan}
    stat, p = mannwhitneyu(a, b, alternative="two-sided")
    return {"test": label, "n_treated": a.size, "n_untreated": b.size,
            "median_treated": float(np.median(a)),
            "median_untreated": float(np.median(b)),
            "p_raw": float(p), "delta": float(cliffs_delta(a, b))}


# ----------------------------------------------------------------------
# 1. load
# ----------------------------------------------------------------------
print("\nloading full object...", flush=True)
adata = sc.read_h5ad(H5AD)
print(f"  {adata.n_obs:,} cells x {adata.n_vars:,} genes", flush=True)

# .X is ALREADY log-normalised (max ~7.58). Do not normalise again.
xmax = adata.X.max()
print(f"  .X max = {xmax:.3f}", flush=True)
assert xmax < 50, (
    f".X max is {xmax} -- expected log-normalised data (<50). "
    "Check the object before continuing; normalising twice is silent."
)
assert "counts" in adata.layers, "layers['counts'] missing -- needed for pseudobulk"

# gene symbols sanity check -- liana matches on var_names
probe = {"IL1B", "IL1R1", "IL1RAP", "NFKB1", "RELA"}
found = probe & set(adata.var_names)
print(f"  symbol check, found {sorted(found)}", flush=True)
assert "IL1B" in adata.var_names, "IL1B not in var_names -- are these symbols?"

adata.obs["arm"] = np.where(
    adata.obs[TREATMENT].astype(str) == UNTREATED_LABEL, "untreated", "treated"
)
print(f"  arms: {adata.obs['arm'].value_counts().to_dict()}", flush=True)

adata = adata[adata.obs[CELLTYPE].isin(KEEP_TYPES)].copy()
adata.obs[CELLTYPE] = adata.obs[CELLTYPE].astype(str)
print(f"  after cell-type filter: {adata.n_obs:,} cells", flush=True)


# ----------------------------------------------------------------------
# 2. pick the interaction resource
# ----------------------------------------------------------------------
available = li.rs.show_resources()
print(f"\nliana resources available: {available}", flush=True)
RESOURCE = "cellchatdb" if "cellchatdb" in available else "consensus"
print(f"using resource: {RESOURCE}", flush=True)
if RESOURCE != "cellchatdb":
    print("  WARNING: cellchatdb not found, fell back to consensus. "
          "Say so in the methods.", flush=True)


# ----------------------------------------------------------------------
# 3. per-patient ligand-receptor inference
# ----------------------------------------------------------------------
pat_treat = adata.obs.groupby(PATIENT, observed=True)["arm"].first()
patients = sorted(adata.obs[PATIENT].unique())

all_lr = []
run_log = []

print(f"\nrunning LR inference for {len(patients)} patients", flush=True)
print("-" * 70, flush=True)

for i, pid in enumerate(patients, 1):
    sub = adata[adata.obs[PATIENT] == pid].copy()
    counts = sub.obs[CELLTYPE].value_counts()
    usable = counts[counts >= MIN_CELLS].index.tolist()

    if len(usable) < MIN_TYPES:
        print(f"[{i:>2}/{len(patients)}] {pid:<10} SKIP "
              f"({len(usable)} usable types)", flush=True)
        run_log.append({"pid": pid, "arm": pat_treat[pid],
                        "n_usable_types": len(usable), "status": "skipped",
                        "n_interactions": 0})
        del sub
        continue

    sub = sub[sub.obs[CELLTYPE].isin(usable)].copy()

    try:
        li.mt.cellchat(
            sub,
            groupby=CELLTYPE,
            resource_name=RESOURCE,
            expr_prop=0.1,
            min_cells=MIN_CELLS,
            use_raw=False,
            n_perms=None,          # see method note at top
            key_added="lr",
            verbose=False,
        )
        res = sub.uns["lr"].copy()
        res[PATIENT] = pid
        res["arm"] = pat_treat[pid]
        all_lr.append(res)
        print(f"[{i:>2}/{len(patients)}] {pid:<10} {pat_treat[pid]:<10} "
              f"{len(usable):>2} types  {len(res):>6,} interactions",
              flush=True)
        run_log.append({"pid": pid, "arm": pat_treat[pid],
                        "n_usable_types": len(usable), "status": "ok",
                        "n_interactions": len(res)})
    except Exception as e:
        print(f"[{i:>2}/{len(patients)}] {pid:<10} FAILED: {e}", flush=True)
        run_log.append({"pid": pid, "arm": pat_treat[pid],
                        "n_usable_types": len(usable),
                        "status": f"failed: {e}", "n_interactions": 0})
    del sub

lr = pd.concat(all_lr, ignore_index=True)
run_log = pd.DataFrame(run_log)

# SAVE BEFORE ANYTHING ELSE CAN CRASH.
# CSV not parquet: parquet needs pyarrow, and a missing optional dependency
# must not destroy a run whose expensive part is already finished.
lr_path = f"{TAB}/aim3_lr_all_patients.csv.gz"
lr.to_csv(lr_path, index=False, compression="gzip")
run_log.to_csv(f"{TAB}/aim3_run_log.csv", index=False)
print(f"\nwrote {lr_path}  ({len(lr):,} rows)", flush=True)
print(f"wrote {TAB}/aim3_run_log.csv", flush=True)
print(f"columns: {lr.columns.tolist()}", flush=True)

SCORE = "lr_probs" if "lr_probs" in lr.columns else "magnitude"
print(f"using score column: {SCORE}", flush=True)

ok_pat = run_log.loc[run_log["status"] == "ok", "pid"].tolist()
print(f"{len(ok_pat)} patients produced results "
      f"({(pat_treat[ok_pat] == 'treated').sum()} treated, "
      f"{(pat_treat[ok_pat] == 'untreated').sum()} untreated)", flush=True)


# ----------------------------------------------------------------------
# 4. identify IL-1 interactions
# ----------------------------------------------------------------------
lig = lr["ligand_complex"].astype(str)
rec = lr["receptor_complex"].astype(str)
is_il1 = lig.str.match(r"^IL1[AB]$") & rec.str.contains("IL1R")

print(f"\nIL-1 interactions found: {int(is_il1.sum()):,} rows", flush=True)
if is_il1.sum() == 0:
    print("  WARNING: no IL-1 rows matched. Ligand names present "
          "containing 'IL1':", flush=True)
    print(sorted(lig[lig.str.contains('IL1')].unique())[:20], flush=True)
else:
    pairs_found = (lr.loc[is_il1, ["ligand_complex", "receptor_complex"]]
                   .drop_duplicates())
    print(pairs_found.to_string(index=False), flush=True)

lr["is_il1"] = is_il1


# ----------------------------------------------------------------------
# 5. patient-level IL-1 summaries
# ----------------------------------------------------------------------
# total interaction magnitude per patient -- the normaliser
total_per_pat = lr.groupby(PATIENT)[SCORE].sum()

rows = []
for pid in ok_pat:
    d = lr[lr[PATIENT] == pid]
    il1 = d[d["is_il1"]]
    rec_row = {"pid": pid, "arm": pat_treat[pid],
               "total_magnitude": float(total_per_pat.get(pid, np.nan)),
               "il1_total": float(il1[SCORE].sum()),
               "il1_n": int(len(il1))}
    rec_row["il1_norm"] = (rec_row["il1_total"] / rec_row["total_magnitude"]
                           if rec_row["total_magnitude"] > 0 else np.nan)

    # IL-1 arriving at malignant cells from any sender
    to_mal = il1[il1["target"] == MALIGNANT]
    rec_row["il1_to_malignant"] = float(to_mal[SCORE].sum())
    rec_row["il1_to_malignant_norm"] = (
        rec_row["il1_to_malignant"] / rec_row["total_magnitude"]
        if rec_row["total_magnitude"] > 0 else np.nan)

    # named sender -> receiver pairs
    for s, t in FOCUS_PAIRS:
        m = (il1["source"] == s) & (il1["target"] == t)
        key = f"il1_{s.replace(' ', '_').replace('+', 'pos')}_to_{t}"
        # NaN, not 0, when the pair was not evaluable in this patient --
        # a missing pair is not the same as a zero-strength pair
        both = ((d["source"] == s).any() and (d["target"] == t).any())
        rec_row[key] = float(il1.loc[m, SCORE].sum()) if both else np.nan
    rows.append(rec_row)

pat = pd.DataFrame(rows).set_index("pid")
pat.to_csv(f"{TAB}/aim3_il1_per_patient.csv")
print(f"\nwrote {TAB}/aim3_il1_per_patient.csv", flush=True)


# ----------------------------------------------------------------------
# 6. downstream response -- did the receiving cells respond?
# ----------------------------------------------------------------------
print("\nscoring TNF-NFkB program in malignant cells (pseudobulk)...",
      flush=True)

prog_files = {"tnf_nfkb": f"{SIG}/tnf_nfkb_genes.txt",
              "interferon": f"{SIG}/interferon_genes.txt",
              "nrp": f"{SIG}/nrp_genes.txt"}
programs = {}
for name, path in prog_files.items():
    with open(path) as fh:
        genes = [g.strip() for g in fh if g.strip()]
    present = [g for g in genes if g in adata.var_names]
    programs[name] = present
    print(f"  {name}: {len(present)}/{len(genes)} genes present", flush=True)

mal = adata[adata.obs[CELLTYPE] == MALIGNANT]
mal_counts = mal.obs[PATIENT].value_counts()
mal_ok = mal_counts[mal_counts >= MIN_CELLS].index.tolist()
print(f"  {len(mal_ok)} patients with >={MIN_CELLS} malignant cells",
      flush=True)

# sum RAW counts per patient, then score once -- same estimator as Aim 1,
# chosen because treated patients have far fewer malignant cells
pb_rows, pb_index = [], []
for pid in mal_ok:
    m = mal[mal.obs[PATIENT] == pid]
    X = m.layers["counts"]
    v = np.asarray(X.sum(axis=0)).ravel() if sp.issparse(X) else X.sum(axis=0)
    pb_rows.append(v)
    pb_index.append(pid)

pb = ad.AnnData(X=np.vstack(pb_rows), var=adata.var.copy())
pb.obs_names = pb_index
pb.obs["arm"] = pat_treat.reindex(pb_index).values
sc.pp.normalize_total(pb, target_sum=1e4)
sc.pp.log1p(pb)
for name, genes in programs.items():
    sc.tl.score_genes(pb, genes, score_name=f"pb_{name}", random_state=SEED)

pb_df = pb.obs[["arm"] + [f"pb_{n}" for n in programs]].copy()
pb_df.to_csv(f"{TAB}/aim3_malignant_pseudobulk_scores.csv")
print(f"wrote {TAB}/aim3_malignant_pseudobulk_scores.csv", flush=True)

merged = pat.join(pb_df.drop(columns="arm"), how="left")
merged.to_csv(f"{TAB}/aim3_patient_table.csv")
print(f"wrote {TAB}/aim3_patient_table.csv", flush=True)


# ----------------------------------------------------------------------
# 7. the tests
# ----------------------------------------------------------------------
print("\n" + "=" * 78, flush=True)
print("PRIMARY AND CONTROL TESTS (patient level, treated vs untreated)",
      flush=True)
print("=" * 78, flush=True)

test_cols = ["il1_total", "il1_norm", "il1_to_malignant",
             "il1_to_malignant_norm"]
test_cols += [c for c in merged.columns if c.startswith("il1_")
              and c.endswith(f"_to_{MALIGNANT}") and c not in test_cols]
test_cols += ["pb_tnf_nfkb", "pb_interferon", "pb_nrp"]

results = []
for col in test_cols:
    if col not in merged.columns:
        continue
    a = merged.loc[merged["arm"] == "treated", col]
    b = merged.loc[merged["arm"] == "untreated", col]
    results.append(compare(a, b, col))

res = pd.DataFrame(results)
valid = res["p_raw"].notna()
res.loc[valid, "q_fdr"] = bh(res.loc[valid, "p_raw"].values)
res = res.sort_values("p_raw")

print(f"\n{'test':<34s} {'nT':>3s} {'nU':>3s} {'medT':>9s} {'medU':>9s} "
      f"{'p':>9s} {'q':>9s} {'delta':>7s}", flush=True)
print("-" * 92, flush=True)
for _, r in res.iterrows():
    star = " *" if pd.notna(r.get("q_fdr")) and r["q_fdr"] < 0.05 else ""
    print(f"{r['test']:<34s} {r['n_treated']:>3.0f} {r['n_untreated']:>3.0f} "
          f"{r['median_treated']:>9.4f} {r['median_untreated']:>9.4f} "
          f"{r['p_raw']:>9.4f} {r.get('q_fdr', np.nan):>9.4f} "
          f"{r['delta']:>+7.3f}{star}", flush=True)

res.to_csv(f"{TAB}/aim3_tests.csv", index=False)
print(f"\nwrote {TAB}/aim3_tests.csv", flush=True)


# ----------------------------------------------------------------------
# 8. specificity panel -- pathways that should NOT separate the arms
# ----------------------------------------------------------------------
print("\n" + "=" * 78, flush=True)
print("SPECIFICITY PANEL -- top 25 ligands by total magnitude", flush=True)
print("if IL-1 is the only thing separating the arms, it should stand out",
      flush=True)
print("=" * 78, flush=True)

top_lig = (lr.groupby("ligand_complex")[SCORE].sum()
           .sort_values(ascending=False).head(25).index.tolist())

panel = []
for lg in top_lig:
    sel = lr[lr["ligand_complex"] == lg]
    per_pat = sel.groupby(PATIENT)[SCORE].sum()
    per_pat = per_pat / total_per_pat.reindex(per_pat.index)   # normalised
    a = per_pat[[p for p in per_pat.index if pat_treat[p] == "treated"]]
    b = per_pat[[p for p in per_pat.index if pat_treat[p] == "untreated"]]
    panel.append(compare(a.values, b.values, lg))

panel = pd.DataFrame(panel)
pv = panel["p_raw"].notna()
panel.loc[pv, "q_fdr"] = bh(panel.loc[pv, "p_raw"].values)
panel = panel.sort_values("p_raw")
panel.to_csv(f"{TAB}/aim3_specificity_panel.csv", index=False)

print(f"\n{'ligand':<20s} {'nT':>3s} {'nU':>3s} {'p':>9s} {'q':>9s} "
      f"{'delta':>7s}", flush=True)
print("-" * 62, flush=True)
for _, r in panel.head(15).iterrows():
    star = " *" if pd.notna(r.get("q_fdr")) and r["q_fdr"] < 0.05 else ""
    print(f"{r['test']:<20s} {r['n_treated']:>3.0f} {r['n_untreated']:>3.0f} "
          f"{r['p_raw']:>9.4f} {r.get('q_fdr', np.nan):>9.4f} "
          f"{r['delta']:>+7.3f}{star}", flush=True)
print(f"\nwrote {TAB}/aim3_specificity_panel.csv", flush=True)


# ----------------------------------------------------------------------
# 9. does IL-1 strength track the downstream response?
# ----------------------------------------------------------------------
print("\n" + "=" * 78, flush=True)
print("IL-1 STRENGTH vs DOWNSTREAM RESPONSE (across patients)", flush=True)
print("=" * 78, flush=True)

corr_rows = []
for xcol in ["il1_to_malignant", "il1_to_malignant_norm"]:
    for ycol in ["pb_tnf_nfkb", "pb_nrp", "pb_interferon"]:
        for subset, name in [(merged, "all"),
                             (merged[merged["arm"] == "treated"], "treated"),
                             (merged[merged["arm"] == "untreated"], "untreated")]:
            d = subset[[xcol, ycol]].dropna()
            if len(d) < 6:
                continue
            rho, p = spearmanr(d[xcol], d[ycol])
            corr_rows.append({"x": xcol, "y": ycol, "subset": name,
                              "n": len(d), "rho": float(rho),
                              "p_raw": float(p)})

corr = pd.DataFrame(corr_rows)
corr.to_csv(f"{TAB}/aim3_il1_vs_response_corr.csv", index=False)
print(f"\n{'x':<26s} {'y':<16s} {'subset':<10s} {'n':>3s} {'rho':>7s} "
      f"{'p':>8s}", flush=True)
print("-" * 76, flush=True)
for _, r in corr.iterrows():
    print(f"{r['x']:<26s} {r['y']:<16s} {r['subset']:<10s} {r['n']:>3.0f} "
          f"{r['rho']:>+7.3f} {r['p_raw']:>8.4f}", flush=True)
print(f"\nwrote {TAB}/aim3_il1_vs_response_corr.csv", flush=True)


# ----------------------------------------------------------------------
# 10. plots -- last, after everything is saved
# ----------------------------------------------------------------------
print("\nplotting...", flush=True)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

plot_cols = [c for c in ["il1_to_malignant", "il1_to_malignant_norm",
                         "il1_total", "pb_tnf_nfkb", "pb_nrp"]
             if c in merged.columns]

fig, axes = plt.subplots(1, len(plot_cols), figsize=(3.2 * len(plot_cols), 4))
if len(plot_cols) == 1:
    axes = [axes]
for axis, col in zip(axes, plot_cols):
    a = merged.loc[merged["arm"] == "untreated", col].dropna()
    b = merged.loc[merged["arm"] == "treated", col].dropna()
    axis.boxplot([a, b], tick_labels=["untreated", "treated"],
                 showfliers=False)
    for j, vals in enumerate([a, b], start=1):
        jitter = np.random.normal(j, 0.05, size=len(vals))
        axis.scatter(jitter, vals, s=14, alpha=0.6, zorder=3)
    row = res[res["test"] == col]
    sub = ""
    if len(row):
        r = row.iloc[0]
        sub = f"p={r['p_raw']:.3g}, d={r['delta']:+.2f}"
    axis.set_title(f"{col}\n{sub}", fontsize=9)
    axis.tick_params(labelsize=8)

plt.tight_layout()
plt.savefig(f"{FIG}/aim3_il1_patient_level.png", dpi=200)
plt.close()
print(f"wrote {FIG}/aim3_il1_patient_level.png", flush=True)

print("\nDONE -- aim3 complete", flush=True)
