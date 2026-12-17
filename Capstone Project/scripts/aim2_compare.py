"""
BIOT 6900 Capstone - Aim 2, levels 2 and 3.

Level 1 (gene overlap) is done: build_tnbc_signature.py found the TNBC persister
signature enriched ~3x in the PDAC TNF-NFkB and interferon STATE programs, and
not significantly in the NRP LINEAGE program. That is the weakest of the three
levels. This script runs the other two, which can contradict it.

LEVEL 2 - cell level
    Do individual malignant cells that score high for the TNBC persister
    signature also score high for each PDAC program? Reported per cell AND per
    patient, because 64k cells make every p-value tiny and meaningless.

LEVEL 3 - regulon level
    The TNBC paper inferred TF activity from the t-statistic of its differential
    expression (persister vs chemonaive) and found NFKB1, STAT1 and JUN as the
    top three regulators. We run the equivalent on PDAC (treated vs untreated,
    and NRP-high vs NRP-low) and ask whether the same TFs come out on top.

    ULM is implemented directly rather than via decoupler, because decoupler's
    API changed at 2.0 and a silent signature mismatch is worse than 15 lines.
    Method: for each TF, regress the gene-level statistic on that TF's signed
    target membership; the slope's t-statistic is the activity score. This is
    what decoupleR's `ulm` does.

Usage:
    python scripts/aim2_compare.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats

ROOT = Path("/scratch/dineshkumar.de/pdac-atlas")
SIG = ROOT / "raw/signatures"
PROC = ROOT / "processed/aim1"
TAB = ROOT / "results/tables"; TAB.mkdir(parents=True, exist_ok=True)
FIG = ROOT / "results/figures"; FIG.mkdir(parents=True, exist_ok=True)
sc.settings.figdir = FIG

PATIENT, TREATMENT, UNTREATED = "pid", "treatment_status", "Untreated"
PROGRAMS = ["nrp", "classical", "basal", "tnf_nfkb", "interferon"]
MIN_CELLS = 30
SEED = 0


def load(name):
    return [g.strip() for g in (SIG / f"{name}_genes.txt").read_text().split() if g.strip()]


# ==================================================================== setup
mal = sc.read_h5ad(PROC / "malignant_scored.h5ad")
pb = sc.read_h5ad(PROC / "pseudobulk_patients.h5ad")
print(f"{mal.n_obs:,} malignant cells | {pb.n_obs} patient pseudobulk profiles")

# Score the TNBC persister signature in the PDAC cells, same way as the programs
per_genes = [g for g in load("tnbc_persister") if g in mal.raw.var_names]
print(f"TNBC persister: {len(per_genes)}/836 genes present in PDAC data")
sc.tl.score_genes(mal, per_genes, score_name="persister_score",
                  ctrl_size=max(50, len(per_genes)), use_raw=True, random_state=SEED)
pb_genes = [g for g in load("tnbc_persister") if g in pb.var_names]
sc.tl.score_genes(pb, pb_genes, score_name="persister_score",
                  ctrl_size=max(50, len(pb_genes)), use_raw=True, random_state=SEED)


# ========================================================== LEVEL 2: cell level
print("\n" + "=" * 78)
print("LEVEL 2  cell-level correlation with the TNBC persister score")
print("=" * 78)

rows = []
for prog in PROGRAMS:
    col = f"{prog}_score"
    if col not in mal.obs:
        continue
    rho_all, _ = stats.spearmanr(mal.obs["persister_score"], mal.obs[col])
    unt = mal.obs[TREATMENT] == UNTREATED
    rho_u, _ = stats.spearmanr(mal.obs.loc[unt, "persister_score"], mal.obs.loc[unt, col])
    rho_t, _ = stats.spearmanr(mal.obs.loc[~unt, "persister_score"], mal.obs.loc[~unt, col])
    # patient level: correlate per-patient means (n=43, honest p-value)
    pm = mal.obs.groupby(PATIENT, observed=True)[["persister_score", col]].mean()
    n = mal.obs.groupby(PATIENT, observed=True).size()
    pm = pm[n >= MIN_CELLS]
    rho_p, p_p = stats.spearmanr(pm["persister_score"], pm[col])
    rows.append(dict(program=prog, rho_cells=round(rho_all, 3),
                     rho_untreated=round(rho_u, 3), rho_treated=round(rho_t, 3),
                     rho_patients=round(rho_p, 3), p_patients=round(p_p, 4),
                     n_patients=len(pm)))

lvl2 = pd.DataFrame(rows).sort_values("rho_cells", ascending=False)
lvl2.to_csv(TAB / "aim2_level2_cell_correlation.csv", index=False)
print(lvl2.to_string(index=False))
print("""
  rho_cells uses 64k cells -> p-values are meaningless, judge the magnitude.
  rho_patients (n<=43) is the one with an interpretable p-value.
  If the ordering here matches level 1 (tnf_nfkb and interferon on top, nrp
  low), the two levels agree. If nrp leads here, level 1 was misleading.
""")


# ======================================================= LEVEL 3: regulon level
print("=" * 78)
print("LEVEL 3  TF activity, comparable to the TNBC analysis")
print("=" * 78)

net = pd.read_csv(SIG / "collectri_network.csv")
print("CollecTRI columns:", list(net.columns)[:8])
# normalise column names across CollecTRI releases
ren = {}
for c in net.columns:
    lc = c.lower()
    if lc in ("source", "tf"): ren[c] = "source"
    elif lc in ("target", "gene"): ren[c] = "target"
    elif lc in ("weight", "mor", "sign"): ren[c] = "weight"
net = net.rename(columns=ren)
if "weight" not in net:
    net["weight"] = 1.0
net = net[["source", "target", "weight"]].dropna()
print(f"network: {net.source.nunique():,} TFs, {len(net):,} edges")


def gene_stats(group_a, group_b, adata):
    """Welch t per gene between two patient sets of a pseudobulk object."""
    A = adata[group_a].X; B = adata[group_b].X
    A = np.asarray(A.todense()) if hasattr(A, "todense") else np.asarray(A)
    B = np.asarray(B.todense()) if hasattr(B, "todense") else np.asarray(B)
    t, _ = stats.ttest_ind(A, B, axis=0, equal_var=False)
    return pd.Series(np.nan_to_num(t), index=adata.var_names)


def ulm(stat, net, min_targets=10):
    """Univariate linear model TF activity (decoupleR's `ulm`, reimplemented)."""
    out = []
    for tf, sub in net.groupby("source"):
        w = sub.set_index("target")["weight"]
        w = w[~w.index.duplicated()].reindex(stat.index).fillna(0.0)
        if (w != 0).sum() < min_targets:
            continue
        x = w.values.astype(float); y = stat.values.astype(float)
        xc = x - x.mean(); yc = y - y.mean()
        denom = (xc ** 2).sum()
        if denom == 0:
            continue
        beta = (xc * yc).sum() / denom
        resid = yc - beta * xc
        dof = len(x) - 2
        se = np.sqrt((resid ** 2).sum() / dof / denom)
        tval = beta / se if se > 0 else 0.0
        out.append(dict(source=tf, score=tval,
                        p_value=2 * stats.t.sf(abs(tval), dof),
                        n_targets=int((w != 0).sum())))
    r = pd.DataFrame(out).sort_values("score", ascending=False).reset_index(drop=True)
    r["ranking"] = np.arange(1, len(r) + 1)
    return r


contrasts = {}

# (a) treated vs untreated, patient pseudobulk - the direct analogue of the
#     TNBC contrast (persister vs chemonaive)
keep = pb.obs["n_malignant"] >= MIN_CELLS
trt = (keep & (pb.obs[TREATMENT] != UNTREATED)).values
unt = (keep & (pb.obs[TREATMENT] == UNTREATED)).values
print(f"\n(a) treated (n={trt.sum()}) vs untreated (n={unt.sum()}), pseudobulk")
contrasts["treated_vs_untreated"] = ulm(gene_stats(trt, unt, pb), net)

# (b) NRP-high vs NRP-low cells - asks what drives the NRP state specifically
q = mal.obs["nrp_score"].quantile([0.25, 0.75])
hi = (mal.obs["nrp_score"] >= q[0.75]).values
lo = (mal.obs["nrp_score"] <= q[0.25]).values
print(f"(b) NRP-high (n={hi.sum():,} cells) vs NRP-low (n={lo.sum():,} cells)")
contrasts["nrp_high_vs_low"] = ulm(gene_stats(hi, lo, mal), net)

KEY = ["NFKB1", "STAT1", "JUN", "SPI1", "IRF1", "RELA", "ETS1", "FOS",
       "IRF7", "FOSL1", "RELB", "JUNB", "GLIS3", "GATA6", "TP63", "NFIB"]

tnbc_rank = {}
f = TAB / "tnbc_tf_enrichment_key.csv"
if f.exists():
    t = pd.read_csv(f)
    tnbc_rank = dict(zip(t["source"], t["ranking"]))

for name, res in contrasts.items():
    res.to_csv(TAB / f"aim2_level3_tf_{name}.csv", index=False)
    print(f"\n--- {name}: top 12 TFs ---")
    print(res.head(12)[["ranking", "source", "score", "p_value", "n_targets"]]
          .to_string(index=False))
    sub = res[res.source.isin(KEY)].copy()
    sub["tnbc_rank"] = sub.source.map(tnbc_rank)
    print(f"\n--- {name}: key regulators vs TNBC ranking ---")
    print(sub[["source", "score", "p_value", "ranking", "tnbc_rank"]]
          .to_string(index=False))

# Concordance: do the two cancers rank TFs the same way?
if tnbc_rank:
    print("\n--- rank concordance with TNBC (shared key TFs) ---")
    for name, res in contrasts.items():
        m = res[res.source.isin(tnbc_rank)].copy()
        m["tnbc"] = m.source.map(tnbc_rank)
        if len(m) >= 5:
            rho, p = stats.spearmanr(m["ranking"], m["tnbc"])
            print(f"  {name:22s} rho={rho:+.2f}  p={p:.3f}  (n={len(m)} TFs)")
            print("     positive rho = same TFs rank high in both cancers")

print("""
INTERPRETING LEVEL 3
  The TNBC paper's top three were NFKB1, STAT1, JUN. If those also rank high in
  PDAC's treated-vs-untreated contrast, the regulatory layer is shared and
  level 1's conclusion holds at a third, independent level.
  Contrast (b) is different: it asks what drives NRP specifically. GLIS3 ranking
  high there would corroborate the 2026 Cell Reports finding and validate the
  whole pipeline. GLIS3 high in (b) but NFKB1 high in (a) would be the cleanest
  possible version of the inducer/output story.
  CAVEAT: CollecTRI is literature-derived and biased toward well-studied TFs.
  Absence of a TF is not evidence it is inactive.
""")
print("tables ->", TAB)
