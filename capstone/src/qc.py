"""
Per-cohort QC for the integrated PDAC malignant-cell atlas.

Design note
-----------
Each cohort is QC'd INDEPENDENTLY, before integration. This is not fussiness:
Hwang is single-nucleus and the other three are single-cell, and nuclei
legitimately carry near-zero mitochondrial reads. A single global mito
threshold would discard whole cohorts, or let through junk in the others.

Every function here records what it removed, so the README can carry a
before/after table rather than an assertion that QC "was done".
"""

from __future__ import annotations

import logging
from dataclasses import dataclass, field, asdict
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import anndata as ad

logger = logging.getLogger(__name__)


@dataclass
class QCReport:
    """What a QC pass actually did. Goes straight into the README table."""

    cohort: str
    assay: str
    n_cells_start: int = 0
    n_genes_start: int = 0
    n_cells_end: int = 0
    n_genes_end: int = 0
    n_removed_min_genes: int = 0
    n_removed_max_genes: int = 0
    n_removed_counts: int = 0
    n_removed_mito: int = 0
    n_removed_doublet: int = 0
    n_samples: int = 0
    median_genes: float = 0.0
    median_counts: float = 0.0
    median_pct_mito: float = 0.0
    warnings: list[str] = field(default_factory=list)

    def to_series(self) -> pd.Series:
        return pd.Series(asdict(self))


def annotate_qc_metrics(adata: ad.AnnData, mito_prefix: str = "MT-") -> ad.AnnData:
    """Add pct_counts_mt, n_genes_by_counts, total_counts to .obs."""
    adata.var["mt"] = adata.var_names.str.startswith(mito_prefix)
    n_mito = int(adata.var["mt"].sum())
    if n_mito == 0:
        logger.warning(
            "No genes matched mito prefix %r - check gene naming "
            "(Ensembl IDs instead of symbols?).",
            mito_prefix,
        )
    sc.pp.calculate_qc_metrics(
        adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True
    )
    return adata


def check_assay_plausibility(adata: ad.AnnData, assay: str) -> list[str]:
    """
    Sanity-check the declared assay against the data.

    A cohort labelled snRNA with 15% median mito is either mislabelled or
    badly contaminated - either way you want to know before integrating.
    """
    warnings: list[str] = []
    med_mito = float(np.median(adata.obs["pct_counts_mt"]))

    if assay == "snRNA" and med_mito > 10:
        warnings.append(
            f"Declared snRNA but median mito is {med_mito:.1f}% - "
            "unexpectedly high for nuclei. Verify the source."
        )
    if assay == "scRNA" and med_mito < 1:
        warnings.append(
            f"Declared scRNA but median mito is {med_mito:.2f}% - "
            "unexpectedly low for whole cells. Is this actually nuclei?"
        )
    for w in warnings:
        logger.warning("[%s] %s", assay, w)
    return warnings


def filter_cells(
    adata: ad.AnnData,
    qc_params: dict,
    report: QCReport,
) -> ad.AnnData:
    """Apply the cohort's own thresholds, counting what each one removes."""
    n = adata.n_obs

    keep = adata.obs["n_genes_by_counts"] >= qc_params["min_genes"]
    report.n_removed_min_genes = int((~keep).sum())
    adata = adata[keep].copy()

    keep = adata.obs["n_genes_by_counts"] <= qc_params["max_genes"]
    report.n_removed_max_genes = int((~keep).sum())
    adata = adata[keep].copy()

    keep = (adata.obs["total_counts"] >= qc_params["min_counts"]) & (
        adata.obs["total_counts"] <= qc_params["max_counts"]
    )
    report.n_removed_counts = int((~keep).sum())
    adata = adata[keep].copy()

    keep = adata.obs["pct_counts_mt"] <= qc_params["max_pct_mito"]
    report.n_removed_mito = int((~keep).sum())
    adata = adata[keep].copy()

    logger.info(
        "Cell filtering: %d -> %d (%.1f%% retained)",
        n,
        adata.n_obs,
        100 * adata.n_obs / max(n, 1),
    )
    return adata


def detect_doublets(
    adata: ad.AnnData,
    sample_key: str = "sample_id",
    expected_rate: float = 0.06,
    random_state: int = 0,
) -> ad.AnnData:
    """
    Scrublet, run PER SAMPLE. Doublet rate depends on loading density, so
    running it on a pooled object is wrong - it would borrow one sample's
    rate for another.
    """
    scores = pd.Series(index=adata.obs_names, dtype=float)
    calls = pd.Series(index=adata.obs_names, dtype="object")

    for sample in adata.obs[sample_key].unique():
        mask = adata.obs[sample_key] == sample
        sub = adata[mask].copy()
        if sub.n_obs < 50:
            logger.warning("Sample %s has %d cells - skipping Scrublet.", sample, sub.n_obs)
            scores[mask.values] = np.nan
            calls[mask.values] = False
            continue
        try:
            sc.pp.scrublet(
                sub,
                expected_doublet_rate=expected_rate,
                random_state=random_state,
                verbose=False,
            )
            scores[mask.values] = sub.obs["doublet_score"].values
            calls[mask.values] = sub.obs["predicted_doublet"].values
        except Exception as exc:  # Scrublet fails on degenerate samples
            logger.warning("Scrublet failed on %s (%s) - keeping all cells.", sample, exc)
            scores[mask.values] = np.nan
            calls[mask.values] = False

    adata.obs["doublet_score"] = scores
    adata.obs["predicted_doublet"] = calls.astype(bool)
    return adata


def run_cohort_qc(
    adata: ad.AnnData,
    cohort: str,
    assay: str,
    qc_params: dict,
    sample_key: str = "sample_id",
    remove_doublets: bool = True,
    min_cells_per_gene: int = 3,
) -> tuple[ad.AnnData, QCReport]:
    """
    Full QC pass for one cohort.

    Returns the filtered object and a report. The raw counts are preserved
    in .layers['counts'] because cNMF and scVI both need raw integers -
    normalising in place and regretting it later is the classic mistake.
    """
    report = QCReport(cohort=cohort, assay=assay)
    report.n_cells_start = adata.n_obs
    report.n_genes_start = adata.n_vars

    if sample_key not in adata.obs:
        raise KeyError(
            f"{cohort}: no '{sample_key}' column in .obs. Per-sample QC and "
            "the integration batch key both depend on it - add it during load."
        )
    report.n_samples = int(adata.obs[sample_key].nunique())

    adata.obs["cohort"] = cohort
    adata.obs["assay"] = assay

    adata = annotate_qc_metrics(adata)
    report.warnings.extend(check_assay_plausibility(adata, assay))

    adata = filter_cells(adata, qc_params, report)

    if remove_doublets:
        adata = detect_doublets(adata, sample_key=sample_key)
        n_dbl = int(adata.obs["predicted_doublet"].sum())
        report.n_removed_doublet = n_dbl
        adata = adata[~adata.obs["predicted_doublet"]].copy()
        logger.info("Removed %d predicted doublets.", n_dbl)

    sc.pp.filter_genes(adata, min_cells=min_cells_per_gene)

    report.n_cells_end = adata.n_obs
    report.n_genes_end = adata.n_vars
    report.median_genes = float(np.median(adata.obs["n_genes_by_counts"]))
    report.median_counts = float(np.median(adata.obs["total_counts"]))
    report.median_pct_mito = float(np.median(adata.obs["pct_counts_mt"]))

    if "counts" not in adata.layers:
        adata.layers["counts"] = adata.X.copy()

    return adata, report


def write_qc_report(reports: list[QCReport], out_path: Path) -> pd.DataFrame:
    """Collect per-cohort reports into the table that goes in the README."""
    df = pd.DataFrame([r.to_series() for r in reports])
    df["pct_retained"] = 100 * df["n_cells_end"] / df["n_cells_start"].replace(0, np.nan)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out_path, index=False)
    logger.info("Wrote QC report to %s", out_path)
    return df
