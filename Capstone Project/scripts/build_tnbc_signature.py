"""
Build the TNBC consensus persister signature from source, and run a first-pass
gene-level overlap against the Hwang PDAC cNMF programs.

Signature definition (Baudre et al., Cancer Research 2026):
    "activation of 836 genes with a log2 expression fold-change over 0.5 and
     adjusted P-value < 1e-4"
We reproduce it from Differential_Analysis_PDX.csv rather than copying Table S4,
so the thresholds are explicit and the count is verifiable.

Usage (with the conda env active):
    python scripts/build_tnbc_signature.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import hypergeom

ROOT = Path("/scratch/dineshkumar.de/pdac-atlas")
SIG = ROOT / "raw/signatures"
REPO = SIG / "tnbc/AP1_Multi_Chemopersistence_TNBC"
DIFF = REPO / "Output/Objects/hg38/PDX/RNA/Common_Analysis/Differential_Analysis_PDX.csv"
TFE = REPO / "Output/Objects/hg38/PDX/RNA/Common_Analysis/TFenrichment_Allsamples_PDX.csv"
COLLECTRI = REPO / "Annotations/TFs_network_CollecTRI.csv"
H5AD = ROOT / "raw/hwang/geo/GSE202051_totaldata-final-toshare.h5ad"
TAB = ROOT / "results/tables"; TAB.mkdir(parents=True, exist_ok=True)

LFC, PADJ, TARGET_N = 0.5, 1e-4, 836

# ------------------------------------------------------------------ signature
d = pd.read_csv(DIFF)
print(f"differential table: {len(d):,} genes, columns {list(d.columns)}")

up = d[(d["logFC"] > LFC) & (d["adj.P.Val"] < PADJ)]
dn = d[(d["logFC"] < -LFC) & (d["adj.P.Val"] < PADJ)]
print(f"\nup   (logFC > {LFC}, adj.P < {PADJ}): {len(up):4d} genes   "
      f"[paper says {TARGET_N}]")
print(f"down (logFC < -{LFC}, adj.P < {PADJ}): {len(dn):4d} genes")

if len(up) == TARGET_N:
    print("EXACT MATCH - signature reproduced from source.")
else:
    print(f"NOTE: got {len(up)}, not {TARGET_N}. Close is fine (gene-symbol "
          "collapsing differs), but record the discrepancy in the README.")

up_genes = sorted(up["Symbol"].dropna().astype(str).unique())
dn_genes = sorted(dn["Symbol"].dropna().astype(str).unique())
(SIG / "tnbc_persister_genes.txt").write_text("\n".join(up_genes) + "\n")
(SIG / "tnbc_persister_down_genes.txt").write_text("\n".join(dn_genes) + "\n")
print(f"\nwrote tnbc_persister_genes.txt ({len(up_genes)} unique symbols)")
print(f"wrote tnbc_persister_down_genes.txt ({len(dn_genes)} unique symbols)")

# sanity: the paper's named hallmarks should be where it says they are
for g, where in [("KRT14", "up"), ("KRT6A", "up"), ("CDH2", "up"),
                 ("SQLE", "down"), ("IDI1", "down"), ("LDLR", "down"),
                 ("HMGCR", "down"), ("JUNB", "up")]:
    got = "up" if g in up_genes else "down" if g in dn_genes else "absent"
    mark = "ok" if got == where else "MISMATCH"
    print(f"  {g:8s} expected {where:5s} got {got:6s} {mark}")

# CollecTRI network, needed for the Aim 2 regulon analysis
if COLLECTRI.exists():
    pd.read_csv(COLLECTRI).to_csv(SIG / "collectri_network.csv", index=False)
    print("\ncopied collectri_network.csv")

# Their TF enrichment result - the direct comparator for Aim 2
if TFE.exists():
    t = pd.read_csv(TFE)
    key = ["JUN", "JUNB", "FOSL1", "FOS", "NFKB1", "RELA", "RELB",
           "STAT1", "IRF1", "IRF7", "SPI1", "ETS1"]
    sub = t[t["source"].isin(key)].sort_values("ranking")
    sub.to_csv(TAB / "tnbc_tf_enrichment_key.csv", index=False)
    print("\nTNBC TF enrichment, key regulators (lower ranking = stronger):")
    print(sub[["source", "score", "p_value", "ranking"]].to_string(index=False))

# ------------------------------------------------------------------ overlap
print("\n" + "=" * 78)
print("FIRST-PASS: gene-level overlap, TNBC persister vs Hwang PDAC programs")
print("=" * 78)

import anndata as ad
adata = ad.read_h5ad(H5AD, backed="r")
hwang_space = set(map(str, adata.var_names))
tnbc_space = set(d["Symbol"].dropna().astype(str))
universe = hwang_space & tnbc_space
print(f"universe = genes measured in both: {len(universe):,}")
print("  (Hwang %d, TNBC %d)" % (len(hwang_space), len(tnbc_space)))

persister = set(up_genes) & universe

rows = []
for name in ["nrp", "classical", "basal", "tnf_nfkb", "interferon"]:
    p = SIG / f"{name}_genes.txt"
    if not p.exists():
        continue
    prog = set(p.read_text().split()) & universe
    ov = persister & prog
    # hypergeometric: P(>= observed overlap)
    pval = hypergeom.sf(len(ov) - 1, len(universe), len(persister), len(prog))
    expected = len(persister) * len(prog) / len(universe)
    rows.append(dict(program=name, n_program=len(prog), n_overlap=len(ov),
                     expected=round(expected, 1),
                     fold=round(len(ov) / expected, 2) if expected else np.nan,
                     p_hypergeom=f"{pval:.2e}",
                     genes=",".join(sorted(ov)[:15])))

r = pd.DataFrame(rows)
r.to_csv(TAB / "aim2_gene_overlap.csv", index=False)
print()
print(r[["program", "n_program", "n_overlap", "expected", "fold",
         "p_hypergeom"]].to_string(index=False))
print("\noverlapping genes (first 15 each):")
for _, row in r.iterrows():
    print(f"  {row['program']:12s} {row['genes']}")

print("""
READ THIS CAREFULLY
  'fold' is observed overlap / overlap expected by chance. Fold ~1 means no
  more sharing than random, whatever the raw count looks like.
  This is ONE of three levels of evidence for Aim 2. Gene overlap alone is
  weak - the cell-level correlation and the regulon test still have to agree
  before claiming the programs are shared.
  The 200-gene cNMF lists are top-weighted genes, not the whole program, so a
  modest overlap understates true program similarity. State that.
""")
