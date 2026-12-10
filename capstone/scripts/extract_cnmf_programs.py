"""
Extract cNMF program gene lists from Hwang 2022 Supplementary Table 2.

Layout (verified 2026-12-08):
  row 2  group headers (merged: Malignant state / Malignant lineage / Fibroblast)
  row 3  program names
  rows 4-203  gene symbols, 200 per program
  col 0  gene rank

Run from /scratch/$USER/pdac-atlas/raw/signatures/
    python extract_cnmf_programs.py
"""
import re
from pathlib import Path
import pandas as pd

XLSX = Path("hwang_supp.xlsx")
OUT = Path("."); OUT.mkdir(exist_ok=True)

d = pd.read_excel(XLSX, sheet_name="Supplementary Table 2", header=None)
groups = d.iloc[2].ffill()      # merged cells -> forward fill
names = d.iloc[3]
body = d.iloc[4:].reset_index(drop=True)

assert str(names[14]).strip() == "Neural-like progenitor", \
    f"col 14 is '{names[14]}', not Neural-like progenitor - layout changed, stop."

written = {}
for col in range(1, d.shape[1]):
    nm = str(names[col]).strip()
    if nm in ("nan", ""):
        continue
    grp = str(groups[col]).replace(" programs", "").strip()
    slug = re.sub(r"[^a-z0-9]+", "_", f"{grp}_{nm}".lower()).strip("_")

    genes = [str(g).strip() for g in body[col].tolist()]
    genes = [g for g in genes if g and g.lower() != "nan"]
    (OUT / f"{slug}.txt").write_text("\n".join(genes) + "\n")
    written[col] = (slug, len(genes), nm)
    print(f"col {col:2d}  {len(genes):3d} genes  {slug}")

# Canonical names expected by aim1_atlas.py
CANON = {14: "nrp_genes.txt", 9: "classical_genes.txt", 10: "basal_genes.txt"}
print()
for col, fname in CANON.items():
    slug, n, nm = written[col]
    (OUT / fname).write_text((OUT / f"{slug}.txt").read_text())
    print(f"{fname:22s} <- '{nm}'  ({n} genes)")

# Programs reserved for Aim 2 / Aim 3 (see note in chat)
for col, fname in {7: "tnf_nfkb_genes.txt", 6: "interferon_genes.txt"}.items():
    slug, n, nm = written[col]
    (OUT / fname).write_text((OUT / f"{slug}.txt").read_text())
    print(f"{fname:22s} <- '{nm}'  ({n} genes)")

# Sanity checks
print("\nchecks:")
counts = {f: len(Path(f).read_text().split()) for f in
          ["nrp_genes.txt", "classical_genes.txt", "basal_genes.txt"]}
print(" ", counts)
assert all(v == 200 for v in counts.values()), "expected 200 genes per program"
nrp = set(Path("nrp_genes.txt").read_text().split())
cls = set(Path("classical_genes.txt").read_text().split())
print(f"  NRP n classical overlap: {len(nrp & cls)} genes (expect small)")
for marker, expect in [("GLIS3", "nrp_genes.txt"), ("GATA6", "classical_genes.txt")]:
    hits = [f for f in counts if marker in Path(f).read_text().split()]
    print(f"  {marker}: {hits or 'not in top-200 of any (fine, not disqualifying)'}")
print("\ndone")
