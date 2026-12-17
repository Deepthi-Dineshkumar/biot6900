#!/usr/bin/env python
"""
Inventory every results table so the figure script can be written against
real column names instead of guesses. Reads only; writes nothing.

Safe on the login node -- pandas only, no scanpy or torch.
"""

import glob
import json
import os

import pandas as pd

TAB = "/scratch/dineshkumar.de/pdac-atlas/results/tables"
FIG = "/scratch/dineshkumar.de/pdac-atlas/results/figures"

print(f"{'=' * 78}")
print("CSV TABLES")
print(f"{'=' * 78}")

for path in sorted(glob.glob(f"{TAB}/*.csv*")):
    name = os.path.basename(path)
    size = os.path.getsize(path)
    try:
        df = pd.read_csv(path, nrows=400)
        full = sum(1 for _ in open(path, "rb")) - 1 if size < 20_000_000 else "?"
        print(f"\n--- {name}   [{size:,} bytes, ~{full} rows]")
        print(f"    columns: {list(df.columns)}")
        with pd.option_context("display.width", 200,
                               "display.max_columns", 50):
            print(df.head(4).to_string(max_colwidth=28))
    except Exception as e:
        print(f"\n--- {name}   UNREADABLE: {e}")

print(f"\n{'=' * 78}")
print("JSON")
print(f"{'=' * 78}")
for path in sorted(glob.glob(f"{TAB}/*.json")):
    print(f"\n--- {os.path.basename(path)}")
    try:
        with open(path) as fh:
            print(json.dumps(json.load(fh), indent=2)[:1500])
    except Exception as e:
        print(f"    UNREADABLE: {e}")

print(f"\n{'=' * 78}")
print("EXISTING FIGURES")
print(f"{'=' * 78}")
for path in sorted(glob.glob(f"{FIG}/*")):
    print(f"  {os.path.basename(path):<46s} "
          f"{os.path.getsize(path):>10,} bytes")

print(f"\n{'=' * 78}")
print("OTHER FILES UNDER results/ AND processed/")
print(f"{'=' * 78}")
for d in ["/scratch/dineshkumar.de/pdac-atlas/processed",
          "/scratch/dineshkumar.de/pdac-atlas/results"]:
    for root, _, files in os.walk(d):
        for f in sorted(files):
            if f.endswith((".h5ad", ".pkl", ".npz", ".pt")):
                p = os.path.join(root, f)
                print(f"  {p.replace('/scratch/dineshkumar.de/pdac-atlas/', ''):<56s}"
                      f" {os.path.getsize(p):>14,} bytes")

print("\nDONE")
