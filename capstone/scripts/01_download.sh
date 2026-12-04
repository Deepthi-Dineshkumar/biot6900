#!/usr/bin/env bash
# Step 1: fetch the open-access cohorts and supporting data.
# Run on Discovery (needs network + ~200GB scratch).
set -euo pipefail

RAW="$(dirname "$0")/../data/raw"
mkdir -p "$RAW"/{hwang,werba,lee,cui_zhou,supporting}

echo "== Hwang GSE202051 =="
echo "Preferred: Single Cell Portal SCP1089 (untreated) + SCP1096 (treated)."
echo "SCP needs a browser login - download manually into $RAW/hwang/"
echo "Fallback: GEO supplementary matrices:"
echo "  https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE202051"

echo "== Werba GSE205013 =="
# wget -P "$RAW/werba" 'ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSE205nnn/GSE205013/suppl/'

echo "== Lee GSE156405 =="
# wget -P "$RAW/lee" 'ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSE156nnn/GSE156405/suppl/'

echo "== Cui Zhou / HTAN - CONTROLLED ACCESS =="
echo "dbGaP phs002371.v1.p1 - submit the application TODAY."
echo "Atlas falls back to three cohorts if approval does not arrive."

echo "== Supporting =="
echo "Gong isogenic + perturbation RNA-seq: https://zenodo.org/records/18263492"
echo "GeoMx spatial: GSE199102"
echo "Shiau spatial: https://doi.org/10.17632/kx6b69n3cb.1"
echo "TCGA PAAD: GDC portal"

echo
echo "NOTE: exact supplementary filenames change; verify each GEO page"
echo "before uncommenting the wget lines."
