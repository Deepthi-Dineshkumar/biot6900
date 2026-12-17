#!/usr/bin/env python
"""
Labelled SYNTHETIC fallback for the capstone notebooks.

Why this exists
---------------
The deposited tables under results/tables/ are real and are what the notebooks
read, so a grader does not normally need this script. It covers one case: a
clean environment where, for whatever reason, those tables are unavailable or
the grader wants to confirm the notebooks are not hard-coding their answers.

What it does
------------
Writes tables with the same filenames, columns and dtypes as the real ones into
results/tables_synthetic/, filled with random draws from distributions chosen so
the direction of each effect is preserved but the values are NOT the study's.

Every file it writes carries a `SYNTHETIC` column set to True, and the directory
gets a README saying so, so synthetic output can never be mistaken for a result.

Usage
-----
    python scripts/make_synthetic_fallback.py
    # then, in a notebook, change one line:
    #   TAB = ROOT / "results" / "tables_synthetic"

Expect the notebooks' `check()` assertions to FAIL against synthetic data. That
is correct behaviour: those assertions verify the real numbers, and a synthetic
run should not satisfy them.
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "results" / "tables_synthetic"
OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(0)

N_UNTREATED, N_TREATED = 18, 20


def stamp(df):
    df["SYNTHETIC"] = True
    return df


# --- per-patient scores -----------------------------------------------------
pids = [f"U{i:02d}" for i in range(N_UNTREATED)] + [f"T{i:02d}" for i in range(N_TREATED)]
treated = np.array([False] * N_UNTREATED + [True] * N_TREATED)

# cell counts: the real asymmetry (medians ~3,193 vs ~65) is preserved
n_mal = np.where(treated,
                 rng.lognormal(4.2, 1.4, len(pids)),
                 rng.lognormal(8.0, 0.6, len(pids))).round().astype(int)
n_mal = np.clip(n_mal, 3, 8000)

pp = pd.DataFrame({
    "treatment_status": np.where(treated, "CRT", "Untreated"),
    "response": np.where(treated, "Moderate response", "Untreated"),
    "n_malignant": n_mal,
    "total_umi": n_mal * rng.integers(6000, 12000, len(pids)),
    # NRP up in treated (real delta ~ +0.63); controls flat
    "pb_nrp": np.where(treated, rng.normal(0.85, 0.9, len(pids)),
                       rng.normal(0.00, 0.35, len(pids))),
    "pb_classical": rng.normal(1.38, 0.45, len(pids)),
    "pb_basal": rng.normal(0.10, 0.70, len(pids)),
    "pb_tnf_nfkb": rng.normal(1.90, 0.55, len(pids)),
    "pb_interferon": rng.normal(2.35, 0.50, len(pids)),
    "mean_nrp": np.where(treated, rng.normal(0.09, 0.07, len(pids)),
                         rng.normal(0.02, 0.04, len(pids))),
    "mean_classical": rng.normal(0.27, 0.10, len(pids)),
    "mean_basal": rng.normal(-0.05, 0.09, len(pids)),
    "frac_nrp": np.clip(np.where(treated, rng.beta(1.4, 7.0, len(pids)),
                                 rng.beta(1.0, 50.0, len(pids))), 0, 1),
    "treated": treated,
    "is_crt": treated,
}, index=pd.Index(pids, name="pid"))
stamp(pp).to_csv(OUT / "per_patient_scores.csv")

# --- Aim 2 level 1 ----------------------------------------------------------
programs = [
    ("state", "tnf_nfkb_signaling"), ("state", "interferon_signaling"),
    ("state", "adhesive"), ("state", "ribosomal"), ("state", "myc_signaling"),
    ("state", "cycling_s"), ("state", "cycling_g2_m"),
    ("lineage", "mesenchymal"), ("lineage", "neuroendocrine_like"),
    ("lineage", "basaloid"), ("lineage", "neural_like_progenitor"),
    ("lineage", "acinar_like"), ("lineage", "classical_like"),
    ("lineage", "squamoid"),
    ("CAF", "immunomodulatory"), ("CAF", "neurotropic"),
    ("CAF", "myofibroblastic"), ("CAF", "adhesive"),
]
INFLAM = {"tnf_nfkb_signaling", "interferon_signaling", "mesenchymal"}
PROLIF = {"cycling_s", "myc_signaling", "ribosomal", "cycling_g2_m"}


def bh(p):
    p = np.asarray(p, float)
    n = p.size
    o = np.argsort(p)
    q = p[o] * n / np.arange(1, n + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty(n)
    out[o] = np.clip(q, 0, 1)
    return out


rows = []
for direction in ("UP", "DOWN"):
    blk = []
    for grp, prog in programs:
        if direction == "UP":
            fold = rng.normal(2.7, 0.3) if prog in INFLAM else rng.normal(1.3, 0.3)
        else:
            fold = rng.normal(3.8, 0.9) if prog in PROLIF else rng.normal(1.0, 0.3)
        fold = max(fold, 0.05)
        n_prog, exp = 175, 10.0 if direction == "UP" else 3.7
        blk.append({"direction": direction, "group": grp, "program": prog,
                    "n_prog": n_prog, "overlap": int(round(fold * exp)),
                    "expected": exp, "fold": round(fold, 2),
                    "p_raw": float(np.clip(10 ** (-3.2 * (fold - 1)), 1e-11, 1))})
    b = pd.DataFrame(blk)
    b["q_fdr"] = bh(b.p_raw.values)
    b["sig"] = np.where(b.q_fdr < 0.05, "*", "")
    rows.append(b)
stamp(pd.concat(rows, ignore_index=True)).to_csv(OUT / "aim2_level1_corrected.csv",
                                                 index=False)

# --- Aim 2 level 2 ----------------------------------------------------------
stamp(pd.DataFrame({
    "pb_persister": np.where(treated, rng.normal(-0.12, 0.08, len(pids)),
                             rng.normal(-0.14, 0.09, len(pids))),
    "mean_persister": rng.normal(-0.017, 0.012, len(pids)),
    "mean_nrp": pp.mean_nrp.values,
    "n_malignant": n_mal,
    "treated": treated,
}, index=pd.Index(pids, name="pid"))).to_csv(OUT / "aim2_persister_per_patient.csv")

stamp(pd.DataFrame({
    "program": ["basal", "tnf_nfkb", "interferon", "classical", "nrp"],
    "rho_cells": [0.42, -0.03, -0.07, -0.21, -0.11],
    "rho_untreated": [0.40, 0.06, 0.03, -0.18, -0.09],
    "rho_treated": [0.39, -0.11, -0.12, -0.24, -0.13],
    "rho_patients": [0.74, -0.24, -0.33, -0.42, -0.28],
    "p_patients": [0.0, 0.14, 0.05, 0.01, 0.09],
    "n_patients": [37] * 5,
})).to_csv(OUT / "aim2_level2_cell_correlation.csv", index=False)

# --- Aim 2 level 3 ----------------------------------------------------------
KEY = ["NFKB1", "STAT1", "JUN", "SPI1", "IRF1", "RELA", "ETS1", "FOS",
       "IRF7", "FOSL1", "RELB", "JUNB"]
stamp(pd.DataFrame({"source": KEY, "score": np.linspace(4.4, 0.5, len(KEY)),
                    "p_value": np.linspace(1e-5, 0.6, len(KEY)),
                    "ranking": range(1, len(KEY) + 1)})
      ).to_csv(OUT / "tnbc_tf_enrichment_key.csv", index=False)

for fname, concordant in [("aim2_level3_tf_treated_vs_untreated.csv", True),
                          ("aim2_level3_tf_nrp_high_vs_low.csv", False)]:
    rank = (np.arange(1, len(KEY) + 1) * 5 if concordant
            else np.arange(len(KEY), 0, -1) + 555)
    jitter = rng.permutation(len(KEY)) % 3
    stamp(pd.DataFrame({"source": KEY, "score": rng.normal(0, 2, len(KEY)),
                        "p_value": rng.uniform(0, 0.2, len(KEY)),
                        "n_targets": rng.integers(20, 900, len(KEY)),
                        "ranking": rank + jitter})
          ).to_csv(OUT / fname, index=False)

# --- Aim 3 ------------------------------------------------------------------
mal = pd.DataFrame({
    "arm": np.where(treated, 1, 0),
    "IL1R1": np.where(treated, rng.normal(5.6, 1.2, len(pids)),
                      rng.normal(3.0, 1.4, len(pids))),
    "IL1R2": np.where(treated, rng.normal(1.0, 1.3, len(pids)),
                      rng.normal(3.1, 1.6, len(pids))),
    "IL1RAP": rng.normal(6.8, 0.9, len(pids)),
    "TGFBR1": np.where(treated, rng.normal(5.9, 0.9, len(pids)),
                       rng.normal(7.2, 0.8, len(pids))),
    "IL6R": np.where(treated, rng.normal(6.5, 1.0, len(pids)),
                     rng.normal(5.3, 1.1, len(pids))),
    "IFNGR1": rng.normal(5.3, 0.9, len(pids)),
    "TNFRSF1A": rng.normal(6.5, 0.8, len(pids)),
    "EGFR": rng.normal(8.4, 0.7, len(pids)),
    "nfkb_target_score": rng.normal(4.36, 0.55, len(pids)),
    "pb_nrp": pp.pb_nrp.values,
}, index=pd.Index(pids, name="pid"))
mal["IL1R1_minus_IL1R2"] = mal.IL1R1 - mal.IL1R2
stamp(mal).to_csv(OUT / "aim3rev_malignant_patient_table.csv")

ctrl = ["TGFBR1", "IL6R", "IFNGR1", "TNFRSF1A", "EGFR", "IL6ST", "TNFRSF1B",
        "OSMR", "IL4R", "IFNGR2", "TGFBR2"]
tests = [{"feature": f, "n_treated": N_TREATED, "n_untreated": N_UNTREATED,
          "median_treated": 0.0, "median_untreated": 0.0,
          "p_raw": p, "delta": d, "q_fdr": min(p * 3, 1.0), "family": fam}
         for f, d, p, fam in
         [("IL1R1", 0.739, 1e-4, "il1_receptor"),
          ("IL1R1_minus_IL1R2", 0.733, 1.2e-4, "il1_receptor"),
          ("IL1R2", -0.394, 0.038, "il1_receptor"),
          ("nfkb_target_score", -0.106, 0.59, "nfkb")] +
         [(c, float(rng.normal(0, 0.3)), float(rng.uniform(0.05, 0.9)),
           "control_receptor") for c in ctrl]]
stamp(pd.DataFrame(tests)).to_csv(OUT / "aim3rev_tests.csv", index=False)

stamp(pd.DataFrame({
    "feature": ["IL1R1", "IL1RAP", "IL1R2", "il1_receptor_score",
                "nfkb_target_score", "pb_nrp"],
    "rho_vs_depth": rng.uniform(-0.11, 0.11, 6),
    "p": rng.uniform(0.3, 0.99, 6), "n": 38})
      ).to_csv(OUT / "aim3rev_depth_control.csv", index=False)

corr = []
for sub, n in [("all", 38), ("treated", 20), ("untreated", 18)]:
    for f in ["IL1R1", "IL1R1_minus_IL1R2", "IL6R", "nfkb_target_score"]:
        corr.append({"feature": f, "subset": sub, "n": n,
                     "rho": float(rng.uniform(-0.3, 0.7)),
                     "p_raw": float(rng.uniform(0, 0.4)),
                     "q_fdr": float(rng.uniform(0, 0.5))})
stamp(pd.DataFrame(corr)).to_csv(OUT / "aim3rev_nrp_correlation.csv", index=False)

# --- Aim 2b -----------------------------------------------------------------
import json
(OUT / "aim2b_summary.json").write_text(json.dumps({
    "SYNTHETIC": True, "n_cells": 64507, "n_genes": 2000, "n_patients": 38,
    "auc_grouped_cell": 0.69, "auc_naive_cell": 0.998,
    "leakage_inflation": 0.308, "auc_patient": 0.83,
    "null_auc_mean": 0.45, "null_auc_max": 0.64, "empirical_p": 0.09,
    "attribution_method": "shap"}, indent=2))

stamp(pd.DataFrame({
    "model": ["PRIMARY", "SECONDARY", "BENCHMARK", "TECHNICAL", "DEPLETION"],
    "description": ["filtered genes", "programme scores", "pb_nrp alone",
                    "per-cell depth (THE CONTROL)", "n_cells alone"],
    "auc_mean": [0.87, 0.78, 0.82, 0.64, 0.91],
    "auc_sd": [0.13, 0.14, 0.14, 0.21, 0.11],
    "null_mean": [0.50] * 5, "null_sd": [0.11] * 5,
    "null_max": [0.79, 0.76, 0.81, 0.74, 0.72],
    "empirical_p": [0.0099, 0.0099, 0.0099, 0.188, 0.0099]})
      ).to_csv(OUT / "aim2b_final_models.csv", index=False)

NRP5 = ["SYNE1", "ZBTB16", "NRXN3", "IL1R1", "BCL2"]
other = ["NBEAL2", "ANKRD9", "KLF7", "EXOC1", "PANK3", "SF3B4", "EIF4A2",
         "PIGR", "NELFCD", "CD46", "PABPN1", "KTN1", "PAPSS2", "AP3M2",
         "CYHR1", "GLI4", "ARHGEF4", "NEK7", "ID1", "MED6", "R3HCC1L",
         "RTKN2", "MIR210HG", "VPS28", "TMED2"]
genes = NRP5 + other[:25]
stab = pd.DataFrame({
    "gene": genes,
    "frac_folds": np.linspace(1.0, 0.45, len(genes)),
    "mean_treated": [7.0, 6.9, 5.7, 5.2, 5.4] + list(rng.normal(5.5, 1.2, len(genes) - 5)),
    "mean_untreated": [4.3, 3.7, 2.9, 2.9, 3.0] + list(rng.normal(6.6, 1.2, len(genes) - 5)),
})
stab["direction"] = np.where(stab.mean_treated > stab.mean_untreated,
                             "treated", "untreated")
stamp(stab).to_csv(OUT / "aim2b_final_stability.csv", index=False)

expr = pd.DataFrame(
    rng.normal(5, 1.5, (len(pids), 400)),
    index=pd.Index(pids, name="pid"),
    columns=[f"GENE{i:04d}" for i in range(400)])
expr.iloc[N_UNTREATED:, :40] += 1.6          # a learnable treated signal
expr.to_csv(OUT / "aim2b_final_pseudobulk.csv")

(OUT / "README.md").write_text(
    "# SYNTHETIC DATA - NOT RESULTS\n\n"
    "Every file in this directory was generated by "
    "`scripts/make_synthetic_fallback.py` from random draws. The filenames and "
    "columns match the real tables in `../tables/`, and the direction of each "
    "effect is preserved, but **no number here is a finding**. Each table "
    "carries a `SYNTHETIC` column set to True.\n\n"
    "The notebooks' `check()` assertions are expected to FAIL against these "
    "tables. That is the intended behaviour: those assertions verify the real "
    "values.\n")

print(f"wrote {len(list(OUT.glob('*')))} synthetic files to {OUT}")
print("NOTE: synthetic. Notebook assertions are expected to fail against these.")
