# BIOT 6900 · Module 11 — Multimodal Fusion for Precision Medicine

**Deepthi Dineshkumar** · Computational Lab 11 · 

Compares six strategies for predicting **5-year survival** from expression, pathology-image embeddings and clinical data:

- **Single modality:** genomics only, imaging only, clinical only
- **Late fusion:** average of the per-modality probabilities
- **Early fusion:** concatenated features fed to one model
- **Joint fusion:** end-to-end network with per-modality encoders

The analysis also includes a subgroup evaluation and a missing-imaging simulation.

## Files

| File | Contents |
|---|---|
| `dineshkumar_deepthi_module11_assignment.ipynb` | Completed, fully executed notebook (Parts A–D) |
| `Module11_report.pdf` | 4-page report (Part E) with the scoreboard figure |
| `scoreboard.png` | Test-AUC scoreboard, saved by the notebook |

## Data

Run on the course's **synthetic TCGA-BRCA-shaped stand-in** (`load_synthetic()`): 950 patients, 800 expression features, a 128-d imaging embedding (616 patients have one) and 4 clinical fields. The results demonstrate the method; they are **not** clinical findings. If `data/brca_multimodal.npz` is placed in a `data/` folder next to the notebook, `load_cohort()` uses the real bundled cohort automatically, and no code changes are needed.

## How to run

```bash
pip install numpy pandas scikit-learn matplotlib
jupyter notebook dineshkumar_deepthi_module11_assignment.ipynb
# Kernel -> Restart & Run All
```

Tested with Python 3.12, numpy 2.4.6 and pandas 2.3.3. The run takes about a minute on a laptop, and all seeds are fixed, so the results are reproducible.

## Key choices

- **Matched cohort:** 616 patients with all three modalities; 334 (35%) dropped, all for missing imaging.
- **Split:** stratified 70/30 (431 train / 185 test), `random_state=7`.
- **Dimensionality reduction:** expression to 40 PCs and imaging to 24 PCs; clinical features are standardized only.
- **No leakage:** every StandardScaler/PCA is fit on the training split only, via `prep()`.

## Results (test AUC)

| genomics | imaging | clinical | late | early | joint |
|---|---|---|---|---|---|
| 0.667 | 0.599 | 0.559 | 0.700 | 0.843 | 0.847 |

- **Fusion helps:** late fusion beats the best single modality.
- **Where you combine matters:** early and joint fusion capture cross-modal interactions that late fusion cannot.
- **Weakest subgroup:** stage 2 (AUC 0.71, n = 41). Her2 (n = 25) is too small to trust.
- **Without imaging:** early fusion with train-mean imputation (0.753) still outperforms late fusion with the imaging vote dropped (0.667).
