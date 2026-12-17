# The PDAC treatment-persistent state is not the pan-cancer persister program

BIOT 6900 capstone · Deepthi Dineshkumar · M.S. Bioinformatics, Northeastern University

The neural-like progenitor (NRP) state that expands in pancreatic cancer after
chemoradiation is **not** an instance of the pan-cancer drug-tolerant persister
program. PDAC does carry a persister-like compartment — the basaloid cells — but
those do not expand after treatment. The cells that look like cross-cancer
persisters are not the cells that survive therapy.

---

## Reproduce the results in five minutes

No cluster, no GPU, no 17 GB download.

```bash
git clone https://github.com/Deepthi-Dineshkumar/biot6900.git && cd biot6900/"Capstone Project"
python -m venv .venv && source .venv/bin/activate     # Python 3.11
pip install -r requirements.txt
jupyter lab notebooks/
```

Run the four notebooks in order. Each one finishes in seconds — except
notebook 4, which refits the patient-level classifier and takes about a minute.

| Notebook | Reproduces | Headline number |
| --- | --- | --- |
| `01_aim1_nrp_enrichment.ipynb` | NRP expands after treatment; controls flat | δ = +0.63, p = 0.0011 |
| `02_aim2_persister_comparison.ipynb` | All three levels of the persister comparison | NRP 1.51-fold, q = 0.16 (n.s.) |
| `03_aim3_il1_axis.ipynb` | IL-1 receptor remodelling, and why the ligand is unmeasurable | IL1R1 δ = +0.74, q = 0.0004 |
| `04_aim2b_classifier.ipynb` | Patient leakage, the depth confound, the valid model | 0.998 → 0.686; patient AUC 0.873 |


## Why the notebooks start from tables, not from the raw data

The expensive steps — loading 224,988 nuclei, training scVI, running
ligand–receptor inference over 43 patients — need a compute node with 64 GB of
RAM and about an hour of CPU. Putting them inside the notebooks would make the
work unreproducible for anyone without cluster access, which is the opposite of
the point.

So the repository is split in two:

```
scripts/     heavy compute, SLURM-submittable, writes results/tables/
notebooks/   load those tables, recompute every statistic, make the figures
```

`results/tables/` is the handoff, and it is in git (~1 MB). Every number in the
report is recomputed in a notebook from those tables — not read out of them —
so the chain from deposited data to published claim is visible and checkable.

The scripts are fully runnable; `data/README.md` documents every download, and a
labelled synthetic fallback covers the case where the real tables are
unavailable.

---

## Full pipeline, from raw GEO data

Only needed to regenerate the tables from scratch.

```bash
conda env create -f environment.yml && conda activate pdac-atlas
# follow data/README.md to download GSE202051 and the signatures, then:
cd signatures && python ../scripts/extract_cnmf_programs.py && cd ..
python scripts/build_tnbc_signature.py

python scripts/aim1_atlas.py --stage A      # design checks; decides scVI vs Harmony
sbatch scripts/run_stageB.sbatch            # scVI integration, ~1 h on 8 CPU cores
python scripts/aim1_stageB2.py              # graph + clustering
python scripts/aim1_stageC.py               # programme scores, pseudobulk, Aim 1 tests

python scripts/aim2_final.py                # level 1 + the direct persister test
python scripts/aim2_compare.py              # levels 2 and 3

python scripts/aim3_setup_check.py          # cell-type feasibility per patient
sbatch scripts/aim3.sbatch                  # CellChat/LIANA ligand-receptor
python scripts/aim3_il1_detection.py        # why the ligand is unmeasurable
python scripts/aim3_matrix_qc.py            # matrix integrity (the MALAT1 diagnosis)
python scripts/aim3_il1_axis.py             # the revised receptor analysis

sbatch scripts/aim2b.sbatch                 # cell-level classifier
python scripts/aim2b_confounds.py           # depth, sex, SHAP direction checks
python scripts/aim2b_depth_final.py         # depth-matched rerun
python scripts/aim2b_patient_final.py       # final patient-level model

python scripts/make_figures.py              # Figures 1-7
```

Set `BASE` at the top of each script to your own working directory.
`aim1_atlas.py --stage B` was superseded by `aim1_stageB2.py` and should not be
run.

---

## Layout

```
notebooks/            four self-checking notebooks (start here)
scripts/              the pipeline, in the order above
results/tables/       per-patient tables, test outputs  <- the notebooks read these
results/figures/      Figures 1-7, PNG and PDF
signatures/           cNMF programme gene lists
data/README.md        every download, and the synthetic fallback
requirements.txt      pinned, notebooks only
requirements-full.txt pinned, full pipeline
environment.yml       conda environment for the scripts
```
