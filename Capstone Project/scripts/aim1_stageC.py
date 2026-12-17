"""
BIOT 6900 Capstone - Aim 1 Stage C (revised for the observed cell-count asymmetry)

Why this differs from the original plan
---------------------------------------
Stage A showed malignant cells per patient:
    untreated  n=18  median 3,193
    treated    n=25  median    65
A per-patient MEAN of per-cell scores is a poor estimator under that asymmetry:
the treated means carry far more sampling noise, which biases toward the null.
Pseudobulk (sum raw counts across a patient's malignant cells, then score once)
pools reads instead of averaging noisy per-cell values, so a 30-cell patient
still contributes a stable profile (~250k UMIs at this depth).

Three estimators are reported for every comparison:
    pb_<program>    pseudobulk score      <- PRIMARY
    mean_<program>  per-cell mean         <- secondary, shows the method matters
    frac_nrp        fraction NRP-assigned <- matches how Hwang reports it

Usage:
    python scripts/aim1_stageC.py
"""
from itertools import combinations
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad
from scipy import sparse
from scipy.stats import mannwhitneyu

ROOT = Path("/scratch/dineshkumar.de/pdac-atlas")
IN   = ROOT / "processed/aim1/malignant_integrated.h5ad"
GENES = ROOT / "raw/signatures"
OUT  = ROOT / "processed/aim1"
FIG  = ROOT / "results/figures"
TAB  = ROOT / "results/tables"
for d in (OUT, FIG, TAB):
    d.mkdir(parents=True, exist_ok=True)
sc.settings.figdir = FIG

PATIENT, TREATMENT, UNTREATED = "pid", "treatment_status", "Untreated"
SEED = 0
LINEAGE = ["nrp", "classical", "basal"]           # scored and tested
EXTRA   = ["tnf_nfkb", "interferon"]              # scored now, used in Aims 2-3
THRESHOLDS = [20, 30, 50, 100]
PRIMARY_THRESHOLD = 30


def load_sig(name):
    p = GENES / f"{name}_genes.txt"
    if not p.exists():
        raise FileNotFoundError(f"{p} missing - run extract_cnmf_programs.py")
    return [g.strip() for g in p.read_text().split("\n") if g.strip()]


def cliffs_delta(a, b):
    """Rank-biserial / Cliff's delta. +1 = a strictly greater, -1 = strictly less."""
    a, b = np.asarray(a), np.asarray(b)
    gt = sum((x > b).sum() for x in a)
    lt = sum((x < b).sum() for x in a)
    return (gt - lt) / (len(a) * len(b))


# ---------------------------------------------------------------- 1. score cells
mal = sc.read_h5ad(IN)
print(f"loaded {mal.n_obs:,} malignant cells, {mal.obs[PATIENT].nunique()} patients")
print("integration:", mal.uns.get("aim1_method", "?"))

sigs = {n: load_sig(n) for n in LINEAGE + EXTRA}
for name, genes in sigs.items():
    present = [g for g in genes if g in mal.raw.var_names]
    print(f"{name:12s} {len(present):3d}/{len(genes)} genes map")
    if len(present) < 0.5 * len(genes):
        print("   WARNING: <50% mapped - check gene symbol convention")
    sc.tl.score_genes(mal, present, score_name=f"{name}_score",
                      ctrl_size=max(50, len(present)), use_raw=True,
                      random_state=SEED)

# Sanity check against the authors' own columns. If these disagree, the NRP
# score - which has no published column to check against - is also suspect.
print("\nsanity check vs author-supplied scores:")
for ours, theirs in [("classical_score", "Moffitt_classical"),
                     ("basal_score", "Moffitt_basal")]:
    if theirs in mal.obs:
        r = np.corrcoef(mal.obs[ours], mal.obs[theirs].astype(float))[0, 1]
        flag = "" if r > 0.4 else "   <-- LOW, investigate before trusting NRP"
        print(f"  {ours:16s} vs {theirs:18s} r={r:+.2f}{flag}")

mal.obs["assigned_state"] = (mal.obs[[f"{n}_score" for n in LINEAGE]]
                             .idxmax(axis=1).str.replace("_score", ""))
print("\nassigned state x treatment:")
print(pd.crosstab(mal.obs["assigned_state"],
                  mal.obs[TREATMENT] == UNTREATED).rename(
                      columns={True: "untreated", False: "treated"}))
# NOTE: argmax labels every cell even when all three scores are low. The
# continuous scores are the result; this label is for plots and frac_nrp.


# ---------------------------------------------------------------- 2. pseudobulk
# Sum RAW counts per patient across malignant cells -> CPM -> log1p -> score.
counts = mal.layers["counts"]
counts = counts.tocsr() if sparse.issparse(counts) else sparse.csr_matrix(counts)
pids = mal.obs[PATIENT].astype(str).values
uniq = pd.unique(pids)
# indicator matrix (patients x cells) @ counts (cells x genes) = summed counts
ind = sparse.csr_matrix(
    (np.ones(len(pids)), (pd.Categorical(pids, categories=uniq).codes,
                          np.arange(len(pids)))),
    shape=(len(uniq), len(pids)))
pb_counts = ind @ counts

pb = ad.AnnData(X=np.asarray(pb_counts.todense()),
                obs=pd.DataFrame(index=pd.Index(uniq, name=PATIENT)),
                var=mal.var.copy())
meta = (mal.obs.groupby(PATIENT, observed=True)
        .agg(**{TREATMENT: (TREATMENT, "first"),
                "response": ("response", "first"),
                "n_malignant": (PATIENT, "size")}))
pb.obs = pb.obs.join(meta)
pb.obs["total_umi"] = pb.X.sum(1)
print(f"\npseudobulk: {pb.n_obs} patients, median {np.median(pb.obs.total_umi):,.0f} UMI")
print("min UMI:", f"{pb.obs.total_umi.min():,.0f}",
      "(a thin patient still has plenty of reads for signature scoring)")

sc.pp.normalize_total(pb, target_sum=1e6)
sc.pp.log1p(pb)
pb.raw = pb
for name, genes in sigs.items():
    present = [g for g in genes if g in pb.var_names]
    sc.tl.score_genes(pb, present, score_name=f"{name}_score",
                      ctrl_size=max(50, len(present)), use_raw=True,
                      random_state=SEED)


# ---------------------------------------------------------------- 3. patient table
per_cell = (mal.obs.groupby(PATIENT, observed=True)
            .agg(**{f"mean_{n}": (f"{n}_score", "mean") for n in LINEAGE},
                 frac_nrp=("assigned_state", lambda s: (s == "nrp").mean())))
tbl = pb.obs[[TREATMENT, "response", "n_malignant", "total_umi"]].copy()
for n in LINEAGE + EXTRA:
    tbl[f"pb_{n}"] = pb.obs[f"{n}_score"].values
tbl = tbl.join(per_cell)
tbl["treated"] = tbl[TREATMENT] != UNTREATED
tbl["is_crt"] = tbl[TREATMENT] == "CRT"
tbl.to_csv(TAB / "per_patient_scores.csv")
print(f"\nwrote {TAB/'per_patient_scores.csv'}")


# ---------------------------------------------------------------- 4. testing
def run(label, trt, unt, metrics):
    rows = []
    for m in metrics:
        t, u = trt[m].dropna(), unt[m].dropna()
        if len(t) < 4 or len(u) < 4:
            rows.append(dict(comparison=label, metric=m, n_treated=len(t),
                             n_untreated=len(u), p=np.nan, delta=np.nan,
                             note="too few patients"))
            continue
        p = mannwhitneyu(t, u, alternative="greater").pvalue
        rows.append(dict(comparison=label, metric=m, n_treated=len(t),
                         n_untreated=len(u),
                         median_treated=round(float(t.median()), 4),
                         median_untreated=round(float(u.median()), 4),
                         p=round(float(p), 5),
                         delta=round(cliffs_delta(t, u), 3), note=""))
    return rows

metrics = [f"pb_{n}" for n in LINEAGE] + [f"mean_{n}" for n in LINEAGE] + ["frac_nrp"]
results = []
for thr in THRESHOLDS:
    k = tbl[tbl.n_malignant >= thr]
    unt = k[~k.treated]
    for label, trt in [(f"all_treated@{thr}", k[k.treated]),
                       (f"CRT_only@{thr}", k[k.is_crt])]:
        results += run(label, trt, unt, metrics)

res = pd.DataFrame(results)
res.to_csv(TAB / "aim1_tests.csv", index=False)

pd.set_option("display.width", 200)
print("\n" + "=" * 90)
print(f"PRIMARY: all treated vs untreated at >={PRIMARY_THRESHOLD} malignant cells")
print("=" * 90)
print(res[res.comparison == f"all_treated@{PRIMARY_THRESHOLD}"]
      .drop(columns=["comparison", "note"]).to_string(index=False))

print("\nSENSITIVITY across thresholds (NRP only):")
print(res[res.metric.isin(["pb_nrp", "mean_nrp", "frac_nrp"])]
      .drop(columns="note").to_string(index=False))

print("""
HOW TO READ THIS
  delta is Cliff's delta: +0.3 small, +0.5 moderate, +0.7 large.
  Report delta alongside p. With n~19 vs 18 a null means "underpowered for
  small effects", not "no effect".
  If pb_nrp and mean_nrp disagree, the pseudobulk value is the one to trust
  here - see the header note on why.
  CRT_only rows are underpowered by design (7-10 patients) and are reported
  as a consistency check on direction, not as an independent test.
""")


# ---------------------------------------------------------------- 5. figures
sc.pl.umap(mal, color=["state", TREATMENT, "assigned_state"],
           save="_aim1_states.png", show=False)
sc.pl.umap(mal, color=[f"{n}_score" for n in LINEAGE],
           save="_aim1_programs.png", show=False)

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

k = tbl[tbl.n_malignant >= PRIMARY_THRESHOLD]
fig, axes = plt.subplots(1, 3, figsize=(12, 4))
for ax, m in zip(axes, ["pb_nrp", "mean_nrp", "frac_nrp"]):
    groups = [k.loc[~k.treated, m], k.loc[k.treated, m]]
    ax.boxplot(groups, tick_labels=["untreated", "treated"], widths=.5,
               showfliers=False)
    for i, g in enumerate(groups, start=1):
        ax.scatter(np.random.normal(i, .06, len(g)), g, s=18, alpha=.7,
                   zorder=3)
    ax.set_title(m); ax.set_ylabel("score")
fig.suptitle(f"NRP, patient level, >={PRIMARY_THRESHOLD} malignant cells")
fig.tight_layout()
fig.savefig(FIG / "aim1_nrp_patient_level.png", dpi=200)
print("figures ->", FIG)

mal.write_h5ad(OUT / "malignant_scored.h5ad")
pb.write_h5ad(OUT / "pseudobulk_patients.h5ad")
print("done")
