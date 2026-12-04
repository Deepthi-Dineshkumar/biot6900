# Integrated PDAC Malignant-Cell Atlas — BIOT6900 Capstone

Resolving the neural-like progenitor (NRP) state in pancreatic ductal
adenocarcinoma: is it one cell state or several, and what induces it?

Deepthi Dineshkumar · BIOT6900 (Prof. Sudhakaran) · Fall 2026

---

## The question

NRP was defined once — consensus NMF on 43 patients in Hwang et al. 2022 —
and every study since, including Gong et al. 2026, has scored that same
200-gene list cohort by cohort. Nobody has integrated the cohorts and asked
whether the program reappears when learned fresh, or whether it splits.

Gong's own data suggests it might: NRP's strongest enrichment is **normal
pancreatic ductal identity** (p = 1.68e-42), above neurogenesis
(p = 5.01e-16). A tissue-repair component and a neural component may be
separable at four times the original sample size.

**Hypothesis.** The NRP program conflates a conserved ductal injury-repair
response with a distinct neural-progenitor component, and the inflammatory
circuit that induces it is strengthened by cytotoxic treatment.

## Aims

1. **Integrated atlas + de novo programs** — four cohorts (~140 patients),
   malignant compartment, consensus NMF.
2. **IL-1β induction circuit** — cell–cell communication across treatment
   status, anchored spatially.
3. *(stretch)* **Outcome and dependencies** — bulk projection, Cox with an
   NRP × treatment interaction, DepMap.

## Cohorts

| Cohort | Accession | Assay | Access |
| --- | --- | --- | --- |
| Hwang 2022 | GSE202051 (SCP1089/SCP1096) | single-**nucleus** | open |
| Werba 2023 | GSE205013 | single-cell | open |
| Lee 2021 | GSE156405 | single-cell | open |
| Cui Zhou 2022 (HTAN) | dbGaP phs002371.v1.p1 | single-cell | **controlled** |

Full registry with QC thresholds: `config/cohorts.yaml`.

## Pipeline

```
scripts/01_download.sh     fetch cohorts (run on Discovery, needs network)
scripts/02_qc.py           per-cohort QC -> data/interim/<cohort>_qc.h5ad
scripts/03_integrate.py    [next] scVI + Harmony, integration metrics
scripts/04_malignant.py    [next] inferCNV -> malignant compartment
scripts/05_cnmf.py         [next] consensus NMF, k scan, robustness
scripts/06_circuit.py      [next] CellChat/CellPhoneDB by treatment status
```

Run QC:

```bash
conda env create -f environment.yml && conda activate pdac-atlas
python scripts/02_qc.py --all          # open cohorts only
python scripts/02_qc.py --cohort hwang
```

## Interpretation notes

Things a reader (or future me) needs to know to trust the output.

**Why QC is per-cohort, not global.** Hwang is single-nucleus; the others
are single-cell. Nuclei legitimately carry near-zero mitochondrial reads,
so one global mito threshold would discard a whole cohort or let junk
through elsewhere. Thresholds live per cohort in `config/cohorts.yaml`, and
`check_assay_plausibility()` flags a cohort whose data contradicts its
declared assay.

**Raw counts are preserved** in `.layers['counts']`. cNMF and scVI both
need raw integers; normalising in place and regretting it later is the
classic mistake.

**Doublet detection is per sample.** Doublet rate depends on loading
density, so pooling samples borrows one sample's rate for another.

**Confounder genes.** Mitochondrial, ribosomal and dissociation-stress
genes (FOS, JUN, HSPs — induced by dissociation, absent in nuclei) are
removed before HVG selection. They encode the assay difference, not
biology. List in `config/cohorts.yaml`.

**The integration success criterion is asymmetric.** Non-malignant cells
*should* mix across cohorts — a macrophage is a macrophage. Malignant cells
*should not* — each patient's CNAs are unique. Hwang reported AMI 0.87 for
malignant vs 0.18 for non-malignant. If integration drives 0.87 down, it
has over-corrected and destroyed the signal. Both directions get measured.

**Patient counts in `config/cohorts.yaml` are published figures** and must
be re-checked against downloaded metadata before being quoted. Hwang is 43;
the other three total ~95 per Gong et al., so ~140 overall.

## Status

- [x] Repo scaffolding, cohort registry, QC module
- [ ] Hwang loader verified against actual SCP file structure
- [ ] Werba / Lee loaders (stubs raise rather than guess)
- [ ] dbGaP application for HTAN submitted
- [ ] Integration, malignant calling, cNMF

## References

1. Hwang WL et al. *Nat Genet* 2022;54:1178–1191.
2. Gong D et al. *Cell Reports* 2026;45:117314.
3. Cui Zhou D et al. *Nat Genet* 2022;54:1390–1405.
4. Werba G et al. *Nat Commun* 2023;14:797.
5. Lee JJ et al. *Clin Cancer Res* 2021;27:5912–5921.
