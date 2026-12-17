"""
Aim 2 - corrected level 1 + the direct persister test.

TWO FIXES / ADDITIONS over aim2_level1_all.py:

1. BH FDR was computed wrong. The step-up must run from the LARGEST p-value
   downward; a forward cummin propagated the smallest q to every row, which is
   why every program came out "significant". Reimplemented and unit-checked
   against a known case below.

2. New direct test. Level 2 correlated the persister SCORE against program
   SCORES, but the persister signature has 835 genes of which only ~30 sit in
   any one cNMF program, so that correlation is dominated by the ~800
   non-overlapping genes and measures global expression similarity, not the
   shared component. The question a reader asks first is simpler:
       Is the TNBC persister score higher in treated patients than untreated?
       And is it higher in NRP cells than in classical/basal cells?
   Both are tested here at the patient level.

Usage:
    python scripts/aim2_final.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
from scipy.stats import hypergeom, mannwhitneyu

ROOT = Path("/scratch/dineshkumar.de/pdac-atlas")
SIG = ROOT / "raw/signatures"
PROC = ROOT / "processed/aim1"
TAB = ROOT / "results/tables"; TAB.mkdir(parents=True, exist_ok=True)
H5AD = ROOT / "raw/hwang/geo/GSE202051_totaldata-final-toshare.h5ad"
DIFF = (SIG / "tnbc/AP1_Multi_Chemopersistence_TNBC/Output/Objects/hg38/PDX/"
        "RNA/Common_Analysis/Differential_Analysis_PDX.csv")

PATIENT, TREATMENT, UNTREATED = "pid", "treatment_status", "Untreated"
MIN_CELLS = 30
SEED = 0


def bh(pvals):
    """Benjamini-Hochberg step-up. Returns q-values in the input order."""
    p = np.asarray(pvals, dtype=float)
    n = p.size
    order = np.argsort(p)
    q = p[order] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]      # step-up from the largest p
    out = np.empty(n)
    out[order] = np.clip(q, 0, 1)
    return out


# unit check: p=[.01,.015,.03,.3] -> raw q = [.04,.03,.04,.3] -> step-up from
# the largest gives [.03,.03,.04,.3]. The old forward-cummin returned .03 for
# every entry, which is the bug this replaces.
_chk = bh([0.01, 0.015, 0.03, 0.3])
assert np.allclose(_chk, [0.03, 0.03, 0.04, 0.3], atol=1e-9), _chk
print("BH implementation check passed\n")


def cliffs_delta(a, b):
    a, b = np.asarray(a), np.asarray(b)
    gt = sum((x > b).sum() for x in a)
    lt = sum((x < b).sum() for x in a)
    return (gt - lt) / (len(a) * len(b))


# ============================================================ LEVEL 1, fixed
a = ad.read_h5ad(H5AD, backed="r")
d = pd.read_csv(DIFF)
U = set(map(str, a.var_names)) & set(d["Symbol"].dropna().astype(str))
del a
print(f"universe: {len(U):,} genes measured in both datasets")

up = set((SIG / "tnbc_persister_genes.txt").read_text().split()) & U
dn = set((SIG / "tnbc_persister_down_genes.txt").read_text().split()) & U
print(f"persister UP {len(up)} | DOWN {len(dn)}\n")

files = sorted(p for p in SIG.glob("*.txt")
               if p.stem.startswith(("malignant_", "fibroblast_")))


def level1(sig, label):
    rows = []
    for f in files:
        prog = set(f.read_text().split()) & U
        if len(prog) < 20:
            continue
        ov = sig & prog
        exp = len(sig) * len(prog) / len(U)
        rows.append(dict(
            direction=label,
            group=("state" if f.stem.startswith("malignant_state") else
                   "lineage" if f.stem.startswith("malignant_lineage") else
                   "CAF"),
            program=f.stem.replace("malignant_state_", "")
                          .replace("malignant_lineage_", "")
                          .replace("fibroblast_", ""),
            n_prog=len(prog), overlap=len(ov), expected=round(exp, 1),
            fold=round(len(ov) / exp, 2) if exp else np.nan,
            p_raw=hypergeom.sf(len(ov) - 1, len(U), len(sig), len(prog))))
    r = pd.DataFrame(rows)
    r["q_fdr"] = bh(r["p_raw"])
    r["sig"] = np.where(r.q_fdr < 0.05, "*", "")
    return r.sort_values("p_raw").reset_index(drop=True)


up_r, dn_r = level1(up, "UP"), level1(dn, "DOWN")
pd.concat([up_r, dn_r]).to_csv(TAB / "aim2_level1_corrected.csv", index=False)
pd.set_option("display.width", 200)
cols = ["group", "program", "n_prog", "overlap", "expected", "fold",
        "p_raw", "q_fdr", "sig"]
for lbl, r in [("PERSISTER UP (836 genes)", up_r),
               ("PERSISTER DOWN (308 genes) - specificity control", dn_r)]:
    print("=" * 88); print(lbl); print("=" * 88)
    print(r[cols].to_string(index=False,
                            float_format=lambda v: f"{v:.3g}"))
    print(f"-> {int((r.q_fdr < 0.05).sum())} of {len(r)} programs survive "
          "q<0.05\n")


# ====================================== DIRECT TEST: is persister score up?
print("=" * 88)
print("DIRECT TEST  is the TNBC persister score higher after treatment?")
print("=" * 88)

mal = sc.read_h5ad(PROC / "malignant_scored.h5ad")
pb = sc.read_h5ad(PROC / "pseudobulk_patients.h5ad")

per_genes = [g for g in (SIG / "tnbc_persister_genes.txt").read_text().split()
             if g in mal.raw.var_names]
sc.tl.score_genes(mal, per_genes, score_name="persister_score",
                  ctrl_size=max(50, len(per_genes)), use_raw=True,
                  random_state=SEED)
pb_genes = [g for g in (SIG / "tnbc_persister_genes.txt").read_text().split()
            if g in pb.var_names]
sc.tl.score_genes(pb, pb_genes, score_name="persister_score",
                  ctrl_size=max(50, len(pb_genes)), use_raw=True,
                  random_state=SEED)

tbl = pd.DataFrame({
    "n_malignant": pb.obs["n_malignant"].values,
    TREATMENT: pb.obs[TREATMENT].values,
    "pb_persister": pb.obs["persister_score"].values,
}, index=pb.obs_names)
tbl = tbl.join(mal.obs.groupby(PATIENT, observed=True)
               .agg(mean_persister=("persister_score", "mean"),
                    mean_nrp=("nrp_score", "mean")))
tbl["treated"] = tbl[TREATMENT] != UNTREATED
k = tbl[tbl.n_malignant >= MIN_CELLS]
print(f"patients: {(~k.treated).sum()} untreated, {k.treated.sum()} treated "
      f"(>={MIN_CELLS} malignant cells)\n")

for m in ["pb_persister", "mean_persister"]:
    t, u = k.loc[k.treated, m], k.loc[~k.treated, m]
    p = mannwhitneyu(t, u, alternative="greater").pvalue
    print(f"  {m:15s} treated={t.median():+.4f}  untreated={u.median():+.4f}  "
          f"p={p:.4f}  delta={cliffs_delta(t, u):+.2f}")

# correlation between persister and NRP at patient level, and within arms
for lbl, sub in [("all patients", k),
                 ("untreated only", k[~k.treated]),
                 ("treated only", k[k.treated])]:
    if len(sub) > 5:
        r = np.corrcoef(sub.pb_persister, sub.mean_nrp)[0, 1]
        print(f"  persister vs NRP, {lbl:16s} r={r:+.2f}  (n={len(sub)})")

# ============================== is the persister score higher in NRP cells?
print("\n" + "=" * 88)
print("DIRECT TEST  is the persister score higher in NRP cells specifically?")
print("=" * 88)
per_state = (mal.obs.groupby([PATIENT, "assigned_state"], observed=True)
             ["persister_score"].mean().unstack())
per_state = per_state[mal.obs.groupby(PATIENT, observed=True).size() >= MIN_CELLS]
print("\nper-patient mean persister score by assigned cell state:")
print(per_state.describe().round(3).to_string())
for s in ["nrp", "basal"]:
    if s in per_state and "classical" in per_state:
        pair = per_state[[s, "classical"]].dropna()
        if len(pair) >= 6:
            st = mannwhitneyu(pair[s], pair["classical"],
                              alternative="greater")
            print(f"\n  {s} vs classical cells (paired patients, n={len(pair)}): "
                  f"p={st.pvalue:.4f}")

tbl.to_csv(TAB / "aim2_persister_per_patient.csv")
print("\ntables ->", TAB)
print("""
HOW TO READ THE DIRECT TEST
  If the persister score is NOT higher in treated patients, then PDAC does not
  simply switch on the TNBC persister program after treatment, and the level-1
  gene overlap reflects shared pathway membership rather than a shared cell
  state. That is still a result - it just changes the wording from "PDAC runs
  the persister program" to "PDAC and TNBC converge on the same inflammatory
  pathways".
  Level 3 (regulon concordance rho=+0.78) is the stronger evidence either way,
  because it tests regulatory activity rather than list membership.
""")
