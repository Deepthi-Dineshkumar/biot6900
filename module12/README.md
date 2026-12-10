# Module 12 - Computational Lab 12: Clinical Trial Design from a PDAC Signature

**Name:** Deepthi Dineshkumar
**Course:** BIOT 6900 - AI-Powered Biotech Workflows (Fall 2026)
**Disease:** Pancreatic ductal adenocarcinoma (PDAC)
**Cohort:** CPTAC-PDAC, LinkedOmicsKB Release 1 (05/08/2023)
**Signature:** top-15 targets from my Module 2 multi-omics ranking (the same 15 genes triaged in Module 3)

## What this folder contains

| File | What it is |
|---|---|
| `BIOT6900_Module12_Graded_ClinicalTrials.ipynb` | Graded Notebook 3, all TODOs completed, with interpretation after every part |
| `Trial_Design_Document_PDAC.pdf` | 5-page trial design document (SIG-PDAC) |
| `README.md` | This file |

## How to re-run

1. Activate the biot6900 environment and install the two extra packages once: `pip install lifelines requests`.
2. Put the files in the layout above, with the notebook run from `biot6900/module12/`.
   - The raw LinkedOmicsKB files come from https://kb.linkedomics.org (Download -> PDAC): *Survival*, *Phenotype*, and *RNAseq, gene level, RSEM, Tumor*.
3. Open the notebook in VS Code or Jupyter and run **Kernel -> Restart & Run All**.
4. Part E calls the live ClinicalTrials.gov API and saves it as `ctgov_live_pull.csv`. The **analysis uses the dated snapshot `ctgov_cache.csv`** so the numbers match the report. If the API is unreachable, the notebook continues on the snapshot.

## Pipeline, step by step

- **A0 - cohort:** OS days are converted to months (/30.44). Eight cases with missing OS time or status are dropped (105 -> 97). WES purity, TMB and CIN index are merged in from the Phenotype table.
- **A - signature:** 7 of the top-15 genes are up in tumour and 8 are down. Each gene is z-scored across patients, and **signature = mean z(up) - mean z(down)**. Genes and directions were fixed in Module 2 from tumour-vs-normal contrasts; survival was never used to build the score, so there is no outcome leakage.
- **B - stratify:** tertile KM plus multivariate log-rank. The trial threshold is pre-specified as **top tertile = high**: KM, log-rank and Cox (binary, continuous, purity/CIN-adjusted), plus a cut-point sensitivity table with sensitivity/specificity for 12-month death.
- **C - prognostic vs predictive:** there is no treatment column, so it is argued from biology. The step includes a proportional-hazards test, a 12-month landmark split and an exploratory per-gene Cox (not used to redefine the signature). Chosen design: **stratified**.
- **D - power:** the Schoenfeld formula, then events converted to patients, plus a threshold-vs-N table and an HR × event-rate sensitivity grid.
- **E - feasibility:** registry summary by phase, status and enrollment; active competitors; active phase 3 trials; stop reasons classified by keywords.
- **F - accrual:** Poisson-gamma simulation for the powered N, plus a sweep over sites × per-site rate and a cv sensitivity check.

## Key results and interpretation notes

| Step | Result | What it means |
|---|---|---|
| Cohort | 97 patients, 71 deaths (73%); median OS 19.8 mo; median follow-up 36.3 mo | Lethal, event-rich population: an OS endpoint is feasible |
| Tertiles | log-rank p = 0.25; median OS 20.8 / 25.0 / 14.3 mo (low / int / high) | No clean ordering; the risk sits in the top tertile |
| High vs not-high | 33 vs 64 patients; HR 1.51 (0.93-2.48), p = 0.096; adjusted for purity/CIN HR 1.27 per unit, p = 0.09 | **Weak, non-significant prognostic trend**, not a purity artefact; the cut is fragile (one boundary patient moves p between ~0.05 and ~0.10) |
| Cut-points | median p = 0.74; top tertile p = 0.096 (pre-specified); top quartile p = 0.001 (post-hoc) | The post-hoc "best" cut is optimal-cut-point bias; I keep the pre-specified one |
| PH / landmark | HR 1.77 (p = 0.008) in year 1 vs 0.95 (p = 0.78) after 12 mo | Signature marks **early death**; PH is violated, so I stratify on it and use RMST as supportive |
| Per-gene | FN1, COL11A1, KRT19 adverse; EPS8L3 protective | Tumour-vs-normal genes ≠ aggressiveness genes; the signal is stromal/epithelial |
| Design | **Biomarker-stratified** | No predictive evidence (no treatment data), so enrichment is not justified; stratification balances arms and tests the interaction |
| Power | HR 0.75, alpha 0.05, 80% power -> **380 deaths, 603 patients** (event rate 0.70, dropout 0.10) | Enrichment to the top tertile would randomise 536 patients but screen 1,608 unless the marker is predictive |
| Registry | 600 trials; 177 active; 13 active phase 3 or phase 2/3; phase 3 median enrollment 358; 79% of stopped trials stopped for operational reasons | Recruitment, not science, is the main failure mode |
| Accrual | 100 sites × 0.3/site/mo: median 20.1, 95th pct 22.2 months (12 sites: about 168 months) | **Feasible but demanding**: needs a cooperative-group network |

## Notes, caveats and anything that did not run

- **Everything runs** top to bottom with Restart & Run All (checked on my machine with lifelines; the live API pull matched the snapshot, 0 new trials). The only network step is Part E; if it fails, the notebook uses the snapshot automatically.
- Proportional-hazards test (lifelines): p = 0.10 on rank time and p = 0.02 on log time; the 12-month landmark split is the main PH evidence.
- Tertiles are assigned on the **rank** of the signature (`rank(method="first")`), not with `pd.qcut` directly. One patient sits exactly on the upper tertile edge, and plain `qcut` could put that patient in a different group on a different machine because of floating-point noise, which would change the reported p-values. Ranking makes the grouping identical everywhere.
- The template's `build_signature()` stand-in is **not** used; the signature is my own Module 2 target list.
- The ClinicalTrials.gov pull is capped at 600 studies (6 pages × 100), so it is a sample of the landscape, not a census. "Pancreatic cancer" also returns some neuroendocrine and non-ductal trials.
- CPTAC has no treatment variable, so the treatment-by-signature interaction (predictive test) could not be run. The template's `else` branch handles this, and Part C argues from biology.
