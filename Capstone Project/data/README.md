# Data access

This directory contains files that are not tracked by Git. All input datasets are publicly available and do not require an application or data-use agreement. **These files are optional and are not required to reproduce the reported results.** For more details, see the root `README.md`.

## What is in the repository, and what is not

| | Where | Size | In git? |
| --- | --- | --- | --- |
| Per-patient result tables | `results/tables/` | ~1 MB | **yes** — these are what the notebooks read |
| cNMF programme gene lists | `signatures/` | ~50 KB | **yes** |
| Figures | `results/figures/` | ~2 MB | **yes** |
| Hwang `.h5ad` (224,988 nuclei) | GEO, download below | 17 GB | no |
| Integrated/scored `.h5ad` | produced by `scripts/`, on the cluster | 2.7 GB each | no |
| Trained scVI model | produced by `scripts/aim1_atlas.py --stage B` | ~15 MB | no |

Large binaries are deliberately excluded. Git handles them badly, GitHub rejects
files over 100 MB, and they are all regenerable from the scripts plus the public
sources below.

## Downloading the raw data

### 1. Hwang et al. 2022 snRNA-seq — the core dataset

GEO accession **GSE202051**. Download on the machine that will run the
pipeline, not a laptop, and inside `screen` or `tmux`:

```bash
mkdir -p data/raw/hwang/geo && cd data/raw/hwang/geo
wget -c https://ftp.ncbi.nlm.nih.gov/geo/series/GSE202nnn/GSE202051/suppl/GSE202051_totaldata-final-toshare.h5ad.gz
gunzip GSE202051_totaldata-final-toshare.h5ad.gz
```

The `.gz` and the unzipped file both exist during `gunzip`, so allow ~35 GB free.

Two notes on this file, both load-bearing and both verified by
`scripts/aim3_matrix_qc.py`:

- `.X` is **already log-normalised** (max 7.58, non-integer). Running `log1p` on
  it again produces plausible-looking numbers that are silently wrong.
- `layers['counts']` holds **raw integer UMIs**, which is what makes scVI's
  negative-binomial likelihood valid.


### 2. TNBC persister signature

Rebuilt from the authors' deposited differential-expression table rather than
transcribed from a supplementary PDF, so the thresholds are explicit and the
count is checkable:

```bash
git clone https://github.com/vallotlab/AP1_Multi_Chemopersistence_TNBC.git \
  signatures/tnbc/
python scripts/build_tnbc_signature.py
```


## Synthetic fallback

If the real tables are unavailable, or you want to confirm the notebooks are not
hard-coding their answers:

```bash
python scripts/make_synthetic_fallback.py
```

This writes `results/tables_synthetic/` with the same filenames, columns and
dtypes, filled from random draws that preserve the direction of each effect but
none of the values. Every file carries a `SYNTHETIC` column set to `True`.
Point a notebook at it by changing one line:

```python
TAB = ROOT / "results" / "tables_synthetic"
```

The notebooks' `check()` assertions will then **fail**, which is the intended
behaviour — those assertions exist to verify the real numbers.
