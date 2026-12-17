#!/usr/bin/env python
"""
Aim 3 (revised) -- is the IL-1 RECEIVING APPARATUS more competent after
treatment, and does receptor availability track the NRP state?

Why the aim changed
-------------------
The original formulation (CellChat IL1B -> IL1R1 ligand-receptor strength,
treated vs untreated) is not answerable in this dataset. Diagnostics:

  MALAT1 detected in 99.0% of cells at mean count 106.4, while ACTB is at
  18%, GAPDH 6%, RPL13A 5%. That is single-NUCLEUS RNA-seq: the nuclear
  lncRNA dominates and cytoplasmic messages are depleted. Median 1,238
  genes per cell. IL1B mean count = 0.0027 across 224,988 cells.

The ligand is below the assay floor. No threshold recovers it, and the
7 IL-1 interactions the first run found across 43 patients were an
artefact of that, not a biological null.

This is also principled rather than a salvage: IL-1beta is controlled at
the level of protein processing, not transcription. Pro-IL-1beta is held
inert until the inflammasome cleaves it, so the transcript was never the
sensitive readout. What IS measurable here is the apparatus --
inflammasome in the senders, receptors on the receivers, NF-kB output
downstream.

Design decisions carried over from Aims 1-2
-------------------------------------------
  * PSEUDOBULK per patient (sum raw counts, then normalise). Treated
    malignant cells are shallower than untreated (median 816 vs 1,475
    genes), so any per-cell estimator is confounded by depth. Summing
    counts first makes depth a property of the patient, not of the
    estimator.
  * PATIENT-LEVEL testing. Mann-Whitney + Cliff's delta on ~20 vs ~18
    patients, never on tens of thousands of cells.
  * A SPECIFICITY PANEL alongside every claim: control cytokine
    receptors that should NOT behave like IL1R1 if the result is about
    IL-1 rather than about inflammation generally.
  * An explicit DEPTH CONTROL, because the depth asymmetry is real and
    needs to be shown not to be driving anything.

Run on a compute node.
"""

import os
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import mannwhitneyu, spearmanr

import scanpy as sc
import anndata as ad

BASE = "/scratch/dineshkumar.de/pdac-atlas"
H5AD = f"{BASE}/raw/hwang/geo/GSE202051_totaldata-final-toshare.h5ad"
SIG = f"{BASE}/raw/signatures"
TAB = f"{BASE}/results/tables"
FIG = f"{BASE}/results/figures"

PATIENT = "pid"
CELLTYPE = "Level 2 Annotation"
TREATMENT = "treatment_status"
UNTREATED_LABEL = "Untreated"
MIN_CELLS = 20
SEED = 0

# ---- gene panels -------------------------------------------------------
# the IL-1 receiving apparatus, on malignant cells
IL1_RECEPTOR = ["IL1R1", "IL1RAP"]
IL1_BRAKE = ["IL1R2", "IL1RN"]          # decoy receptor + antagonist

# the sending apparatus, in macrophages
INFLAMMASOME = ["NLRP3", "CASP1", "PYCARD", "GSDMD", "AIM2", "NLRC4",
                "IL1B", "IL18"]

# downstream NF-kB output, in malignant cells
NFKB_TARGETS = ["NFKBIA", "TNFAIP3", "NFKB1", "NFKB2", "RELB", "BIRC3",
                "CXCL1", "CXCL2", "ICAM1", "TRAF1", "SOD2", "CCL20",
                "BCL3", "NFKBIE", "PLAU", "SERPINB2"]

# control receptors -- other cytokine receptors on malignant cells.
# if the IL1R1 result is about IL-1 specifically, these should not
# behave the same way.
CONTROL_RECEPTOR = ["TNFRSF1A", "TNFRSF1B", "IFNGR1", "IFNGR2", "IL6R",
                    "IL6ST", "TGFBR1", "TGFBR2", "EGFR", "IL4R", "OSMR"]

np.random.seed(SEED)
os.makedirs(TAB, exist_ok=True)
os.makedirs(FIG, exist_ok=True)


# ----------------------------------------------------------------------
# statistics -- same implementations as Aims 1 and 2
# ----------------------------------------------------------------------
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


assert np.allclose(bh([0.01, 0.015, 0.03, 0.3]), [0.03, 0.03, 0.04, 0.3],
                   atol=1e-9)
print("BH implementation check passed", flush=True)


def cliffs_delta(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.size == 0 or b.size == 0:
        return np.nan
    return ((a[:, None] > b[None, :]).sum()
            - (a[:, None] < b[None, :]).sum()) / (a.size * b.size)


def compare(df, col, label=None):
    a = df.loc[df["arm"] == "treated", col].dropna().values
    b = df.loc[df["arm"] == "untreated", col].dropna().values
    if a.size < 3 or b.size < 3:
        return None
    _, p = mannwhitneyu(a, b, alternative="two-sided")
    return {"feature": label or col, "n_treated": a.size,
            "n_untreated": b.size,
            "median_treated": float(np.median(a)),
            "median_untreated": float(np.median(b)),
            "p_raw": float(p), "delta": float(cliffs_delta(a, b))}


def run_family(df, cols, name):
    """Test a panel of features and BH-correct WITHIN that panel."""
    rows = [r for r in (compare(df, c) for c in cols if c in df.columns)
            if r is not None]
    if not rows:
        return pd.DataFrame()
    out = pd.DataFrame(rows)
    out["q_fdr"] = bh(out["p_raw"].values)
    out["family"] = name
    return out.sort_values("p_raw")


def show(tbl, title):
    print("\n" + "=" * 84, flush=True)
    print(title, flush=True)
    print("=" * 84, flush=True)
    if not len(tbl):
        print("  (nothing testable)", flush=True)
        return
    print(f"{'feature':<16s} {'nT':>3s} {'nU':>3s} {'medT':>9s} "
          f"{'medU':>9s} {'p':>9s} {'q':>9s} {'delta':>7s}", flush=True)
    print("-" * 74, flush=True)
    for _, r in tbl.iterrows():
        star = " *" if r["q_fdr"] < 0.05 else ""
        print(f"{r['feature']:<16s} {r['n_treated']:>3.0f} "
              f"{r['n_untreated']:>3.0f} {r['median_treated']:>9.3f} "
              f"{r['median_untreated']:>9.3f} {r['p_raw']:>9.4f} "
              f"{r['q_fdr']:>9.4f} {r['delta']:>+7.3f}{star}", flush=True)


# ----------------------------------------------------------------------
# load
# ----------------------------------------------------------------------
print("\nloading...", flush=True)
adata = sc.read_h5ad(H5AD)
print(f"  {adata.n_obs:,} cells x {adata.n_vars:,} genes", flush=True)
assert "counts" in adata.layers
assert np.allclose(adata.layers["counts"].data,
                   np.round(adata.layers["counts"].data)), "counts not integral"

adata.obs["arm"] = np.where(
    adata.obs[TREATMENT].astype(str) == UNTREATED_LABEL, "untreated", "treated")


def pseudobulk(cell_type):
    """Sum RAW counts per patient within one cell type, then log2-CPM.

    Returns (expression DataFrame [patients x genes], metadata DataFrame).
    Patients below MIN_CELLS are dropped.
    """
    sub = adata[adata.obs[CELLTYPE] == cell_type]
    counts = sub.obs[PATIENT].value_counts()
    keep = counts[counts >= MIN_CELLS].index.tolist()

    rows, idx, meta = [], [], []
    for pid in keep:
        m = sub[sub.obs[PATIENT] == pid]
        X = m.layers["counts"]
        v = np.asarray(X.sum(axis=0)).ravel() if sp.issparse(X) \
            else np.asarray(X).sum(axis=0)
        ng = np.asarray((X != 0).sum(axis=1)).ravel() if sp.issparse(X) \
            else (np.asarray(X) != 0).sum(axis=1)
        rows.append(v)
        idx.append(pid)
        meta.append({"pid": pid, "arm": m.obs["arm"].iloc[0],
                     "n_cells": m.n_obs,
                     "median_genes_per_cell": float(np.median(ng)),
                     "total_counts": float(v.sum())})

    M = np.vstack(rows)
    cpm = M / M.sum(axis=1, keepdims=True) * 1e6
    expr = pd.DataFrame(np.log2(cpm + 1), index=idx,
                        columns=adata.var_names)
    md = pd.DataFrame(meta).set_index("pid")
    print(f"  {cell_type}: {len(idx)} patients "
          f"({(md['arm'] == 'treated').sum()} treated, "
          f"{(md['arm'] == 'untreated').sum()} untreated)", flush=True)
    return expr, md


print("\nbuilding pseudobulk profiles (sum raw counts -> log2 CPM)...",
      flush=True)
mal_expr, mal_md = pseudobulk("Malignant")
mac_expr, mac_md = pseudobulk("Macrophage")


# ----------------------------------------------------------------------
# program scores on the malignant pseudobulk
# ----------------------------------------------------------------------
print("\nscoring cNMF programs on malignant pseudobulk...", flush=True)
pb = ad.AnnData(X=mal_expr.values.copy(), var=pd.DataFrame(index=mal_expr.columns))
pb.obs_names = mal_expr.index
for name in ["nrp", "classical", "basal", "tnf_nfkb", "interferon"]:
    path = f"{SIG}/{name}_genes.txt"
    if not os.path.exists(path):
        continue
    with open(path) as fh:
        genes = [g.strip() for g in fh if g.strip() and g.strip() in pb.var_names]
    sc.tl.score_genes(pb, genes, score_name=f"pb_{name}", random_state=SEED)
    print(f"  {name}: {len(genes)} genes", flush=True)

mal = mal_md.join(pd.DataFrame(
    {c: pb.obs[c].values for c in pb.obs.columns if c.startswith("pb_")},
    index=pb.obs_names))


def add_genes(target, expr, genes, prefix=""):
    found = [g for g in genes if g in expr.columns]
    miss = [g for g in genes if g not in expr.columns]
    if miss:
        print(f"  not in var_names, skipped: {miss}", flush=True)
    for g in found:
        target[prefix + g] = expr[g].reindex(target.index).values
    return found


print("\nattaching gene panels to malignant table...", flush=True)
g_rec = add_genes(mal, mal_expr, IL1_RECEPTOR)
g_brake = add_genes(mal, mal_expr, IL1_BRAKE)
g_ctrl = add_genes(mal, mal_expr, CONTROL_RECEPTOR)
g_nfkb = add_genes(mal, mal_expr, NFKB_TARGETS)

# composite scores
mal["il1_receptor_score"] = mal[g_rec].mean(axis=1)
if "IL1R1" in mal.columns and "IL1R2" in mal.columns:
    # signalling receptor vs decoy -- the net receptivity of the cell
    mal["IL1R1_minus_IL1R2"] = mal["IL1R1"] - mal["IL1R2"]
mal["nfkb_target_score"] = mal[g_nfkb].mean(axis=1)

print("\nattaching inflammasome panel to macrophage table...", flush=True)
g_inf = add_genes(mac_md, mac_expr, INFLAMMASOME)
mac_md["inflammasome_score"] = mac_md[[g for g in g_inf
                                       if g not in ("IL1B", "IL18")]].mean(axis=1)

mal.to_csv(f"{TAB}/aim3rev_malignant_patient_table.csv")
mac_md.to_csv(f"{TAB}/aim3rev_macrophage_patient_table.csv")
print(f"\nwrote {TAB}/aim3rev_malignant_patient_table.csv", flush=True)
print(f"wrote {TAB}/aim3rev_macrophage_patient_table.csv", flush=True)


# ----------------------------------------------------------------------
# depth control -- state it before interpreting anything
# ----------------------------------------------------------------------
print("\n" + "=" * 84, flush=True)
print("DEPTH CONTROL", flush=True)
print("treated malignant cells are shallower; depth biases detection DOWN,", flush=True)
print("so an INCREASE in treated cells is the conservative direction", flush=True)
print("=" * 84, flush=True)
d = compare(mal, "median_genes_per_cell")
print(f"  median genes/cell   treated {d['median_treated']:.0f}  vs  "
      f"untreated {d['median_untreated']:.0f}   "
      f"p={d['p_raw']:.4f}  delta={d['delta']:+.3f}", flush=True)

depth_rows = []
for col in ["IL1R1", "IL1RAP", "IL1R2", "il1_receptor_score",
            "nfkb_target_score", "pb_nrp"]:
    if col not in mal.columns:
        continue
    sel = mal[[col, "median_genes_per_cell"]].dropna()
    rho, p = spearmanr(sel[col], sel["median_genes_per_cell"])
    depth_rows.append({"feature": col, "rho_vs_depth": float(rho),
                       "p": float(p), "n": len(sel)})
    print(f"  {col:<22s} vs depth:  rho={rho:+.3f}  p={p:.4f}", flush=True)
pd.DataFrame(depth_rows).to_csv(f"{TAB}/aim3rev_depth_control.csv", index=False)


# ----------------------------------------------------------------------
# the tests
# ----------------------------------------------------------------------
t_rec = run_family(mal, g_rec + g_brake + ["il1_receptor_score",
                                           "IL1R1_minus_IL1R2"],
                   "il1_receptor")
show(t_rec, "A. IL-1 RECEIVING APPARATUS ON MALIGNANT CELLS")

t_ctrl = run_family(mal, g_ctrl, "control_receptor")
show(t_ctrl, "B. CONTROL CYTOKINE RECEPTORS (specificity panel)\n"
             "   these should NOT move like IL1R1 if the result is IL-1 specific")

t_nfkb = run_family(mal, ["nfkb_target_score", "pb_tnf_nfkb",
                          "pb_interferon", "pb_nrp"] + g_nfkb, "nfkb")
show(t_nfkb, "C. DOWNSTREAM NF-kB OUTPUT AND PROGRAM SCORES")

mac_tbl = mac_md.copy()
t_inf = run_family(mac_tbl, g_inf + ["inflammasome_score"], "inflammasome")
show(t_inf, "D. INFLAMMASOME / SENDING APPARATUS IN MACROPHAGES")

tests = pd.concat([t_rec, t_ctrl, t_nfkb, t_inf], ignore_index=True)
tests.to_csv(f"{TAB}/aim3rev_tests.csv", index=False)
print(f"\nwrote {TAB}/aim3rev_tests.csv", flush=True)


# ----------------------------------------------------------------------
# the mechanistic link -- does receptivity track NRP?
# ----------------------------------------------------------------------
print("\n" + "=" * 84, flush=True)
print("E. DOES IL-1 RECEPTIVITY TRACK THE NRP STATE? (across patients)", flush=True)
print("control receptors included -- if only IL1R1 tracks NRP, that is", flush=True)
print("specific; if every receptor does, it is a general inflammation axis", flush=True)
print("=" * 84, flush=True)

corr = []
for col in (g_rec + g_brake + ["il1_receptor_score", "IL1R1_minus_IL1R2",
                               "nfkb_target_score"] + g_ctrl):
    if col not in mal.columns:
        continue
    for subset, nm in [(mal, "all"),
                       (mal[mal["arm"] == "treated"], "treated"),
                       (mal[mal["arm"] == "untreated"], "untreated")]:
        s = subset[[col, "pb_nrp"]].dropna()
        if len(s) < 8:
            continue
        rho, p = spearmanr(s[col], s["pb_nrp"])
        corr.append({"feature": col, "subset": nm, "n": len(s),
                     "rho": float(rho), "p_raw": float(p)})

corr = pd.DataFrame(corr)
for nm in corr["subset"].unique():
    m = corr["subset"] == nm
    corr.loc[m, "q_fdr"] = bh(corr.loc[m, "p_raw"].values)
corr = corr.sort_values(["subset", "p_raw"])
corr.to_csv(f"{TAB}/aim3rev_nrp_correlation.csv", index=False)

for nm in ["all", "treated", "untreated"]:
    sel = corr[corr["subset"] == nm]
    if not len(sel):
        continue
    print(f"\n[{nm}]", flush=True)
    print(f"{'feature':<22s} {'n':>3s} {'rho':>7s} {'p':>8s} {'q':>8s}",
          flush=True)
    print("-" * 52, flush=True)
    for _, r in sel.head(12).iterrows():
        star = " *" if r["q_fdr"] < 0.05 else ""
        print(f"{r['feature']:<22s} {r['n']:>3.0f} {r['rho']:>+7.3f} "
              f"{r['p_raw']:>8.4f} {r['q_fdr']:>8.4f}{star}", flush=True)

print(f"\nwrote {TAB}/aim3rev_nrp_correlation.csv", flush=True)


# ----------------------------------------------------------------------
# plots -- last
# ----------------------------------------------------------------------
print("\nplotting...", flush=True)
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

panel = [c for c in ["IL1R1", "IL1R1_minus_IL1R2", "il1_receptor_score",
                     "nfkb_target_score", "pb_nrp"] if c in mal.columns]
fig, axes = plt.subplots(1, len(panel) + 1,
                         figsize=(3.1 * (len(panel) + 1), 4))
for axis, col in zip(axes, panel):
    a = mal.loc[mal["arm"] == "untreated", col].dropna()
    b = mal.loc[mal["arm"] == "treated", col].dropna()
    axis.boxplot([a, b], tick_labels=["untr", "treat"], showfliers=False)
    for j, vals in enumerate([a, b], start=1):
        axis.scatter(np.random.normal(j, 0.05, len(vals)), vals,
                     s=16, alpha=0.65, zorder=3)
    r = tests[tests["feature"] == col]
    sub = (f"p={r.iloc[0]['p_raw']:.3g}, d={r.iloc[0]['delta']:+.2f}"
           if len(r) else "")
    axis.set_title(f"{col}\n{sub}", fontsize=9)
    axis.tick_params(labelsize=8)

# the mechanistic scatter
axis = axes[-1]
for arm, mk in [("untreated", "o"), ("treated", "^")]:
    s = mal[mal["arm"] == arm][["IL1R1", "pb_nrp"]].dropna()
    axis.scatter(s["IL1R1"], s["pb_nrp"], marker=mk, s=28, alpha=0.75,
                 label=arm)
axis.set_xlabel("IL1R1 (log2 CPM)", fontsize=8)
axis.set_ylabel("pb_nrp", fontsize=8)
axis.legend(fontsize=7)
axis.set_title("IL1R1 vs NRP", fontsize=9)
axis.tick_params(labelsize=8)

plt.tight_layout()
plt.savefig(f"{FIG}/aim3rev_il1_axis.png", dpi=200)
plt.close()
print(f"wrote {FIG}/aim3rev_il1_axis.png", flush=True)

print("\nDONE -- aim3 revised complete", flush=True)
