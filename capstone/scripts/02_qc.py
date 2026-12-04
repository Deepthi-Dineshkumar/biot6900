#!/usr/bin/env python
"""
Step 2: per-cohort QC.

Usage
-----
    python scripts/02_qc.py --cohort hwang
    python scripts/02_qc.py --all

Input : data/raw/<cohort>/  (see scripts/01_download.sh)
Output: data/interim/<cohort>_qc.h5ad
        results/tables/qc_report.csv

The loader for each cohort is deliberately separate. These datasets are
deposited in different shapes - some as 10x MTX directories, some as a
single h5ad, some as per-sample CSVs - and pretending otherwise with one
generic loader produces silent misalignment.
"""

from __future__ import annotations

import argparse
import logging
import sys
from pathlib import Path

import scanpy as sc
import yaml

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO))

from src.qc import run_cohort_qc, write_qc_report, QCReport  # noqa: E402

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    handlers=[
        logging.StreamHandler(),
        logging.FileHandler(REPO / "logs" / "02_qc.log"),
    ],
)
logger = logging.getLogger(__name__)

RAW = REPO / "data" / "raw"
INTERIM = REPO / "data" / "interim"


# --------------------------------------------------------------------------
# Cohort loaders
#
# Each must return an AnnData with RAW COUNTS in .X and, in .obs:
#   sample_id        - per-sample identifier (batch key for integration)
#   patient_id       - per-patient identifier (random effect in all stats)
#   treatment_status - 'untreated' | 'treated'  (harmonise regimen labels)
#
# TODO on first run: inspect the actual deposited structure and fill these
# in. The stubs raise rather than guess, so a wrong assumption fails loudly.
# --------------------------------------------------------------------------


def load_hwang() -> sc.AnnData:
    """
    GSE202051 / SCP1089 + SCP1096.

    Single Cell Portal is faster than raw GEO here and ships the author
    cell-type and cNMF annotations, which Aim 1.5 benchmarks against.
    Keep those columns - do not strip them during harmonisation.
    """
    path = RAW / "hwang"
    h5ads = sorted(path.glob("*.h5ad"))
    if not h5ads:
        raise FileNotFoundError(
            f"No .h5ad in {path}. Download SCP1089 (untreated) and SCP1096 "
            "(treated) first, or fall back to GSE202051 supplementary matrices."
        )
    if len(h5ads) == 1:
        adata = sc.read_h5ad(h5ads[0])
    else:
        parts = [sc.read_h5ad(p) for p in h5ads]
        adata = sc.concat(parts, label="scp_study", keys=[p.stem for p in h5ads])
    _require_obs(adata, "hwang")
    return adata


def load_werba() -> sc.AnnData:
    """GSE205013."""
    raise NotImplementedError(
        "Inspect GSE205013 supplementary file structure, then implement. "
        "Likely per-sample 10x MTX directories -> sc.read_10x_mtx per sample, "
        "then sc.concat with sample_id as the key."
    )


def load_lee() -> sc.AnnData:
    """GSE156405."""
    raise NotImplementedError("Inspect GSE156405 structure, then implement.")


def load_cui_zhou() -> sc.AnnData:
    """dbGaP phs002371.v1.p1 (HTAN) - controlled access."""
    raise NotImplementedError(
        "Requires dbGaP approval. If access has not arrived, run the atlas "
        "on the three open cohorts - this is the documented fallback."
    )


LOADERS = {
    "hwang": load_hwang,
    "werba": load_werba,
    "lee": load_lee,
    "cui_zhou": load_cui_zhou,
}

REQUIRED_OBS = ["sample_id", "patient_id", "treatment_status"]


def _require_obs(adata: sc.AnnData, cohort: str) -> None:
    missing = [c for c in REQUIRED_OBS if c not in adata.obs]
    if missing:
        raise KeyError(
            f"{cohort}: .obs is missing {missing}. Map these from the cohort "
            f"metadata before QC - integration and every patient-level test "
            f"depend on them. Available: {list(adata.obs.columns)[:25]}"
        )


def process_cohort(cohort: str, cfg: dict) -> QCReport:
    logger.info("=" * 60)
    logger.info("Cohort: %s", cohort)

    spec = cfg["cohorts"][cohort]
    adata = LOADERS[cohort]()
    logger.info("Loaded %d cells x %d genes", adata.n_obs, adata.n_vars)

    adata, report = run_cohort_qc(
        adata,
        cohort=cohort,
        assay=spec["assay"],
        qc_params=spec["qc"],
    )

    INTERIM.mkdir(parents=True, exist_ok=True)
    out = INTERIM / f"{cohort}_qc.h5ad"
    adata.write_h5ad(out, compression="gzip")
    logger.info("Wrote %s (%d cells)", out, adata.n_obs)

    for w in report.warnings:
        logger.warning("ATTENTION: %s", w)

    return report


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", choices=list(LOADERS))
    ap.add_argument("--all", action="store_true")
    args = ap.parse_args()

    cfg = yaml.safe_load((REPO / "config" / "cohorts.yaml").read_text())

    if args.all:
        targets = [c for c, s in cfg["cohorts"].items() if s["access"] == "open"]
        logger.info("Processing open-access cohorts: %s", targets)
    elif args.cohort:
        targets = [args.cohort]
    else:
        ap.error("Pass --cohort <name> or --all")

    reports = []
    for cohort in targets:
        try:
            reports.append(process_cohort(cohort, cfg))
        except NotImplementedError as exc:
            logger.warning("Skipping %s: %s", cohort, exc)
        except Exception:
            logger.exception("Failed on %s", cohort)

    if reports:
        df = write_qc_report(reports, REPO / "results" / "tables" / "qc_report.csv")
        print("\n" + df.to_string(index=False))


if __name__ == "__main__":
    main()
