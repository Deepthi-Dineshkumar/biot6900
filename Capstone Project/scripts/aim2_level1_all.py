"""
Aim 2, level 1 - complete version.

The first pass tested 5 hand-picked programs. That invites the question of why
those five. This tests ALL 18 Hwang cNMF programs against the TNBC persister
signature with Benjamini-Hochberg FDR correction, so the result does not depend
on which programs were chosen in advance.

Motivation for redoing it: the Moffitt check showed that what Moffitt called
"basal-like" corresponds to Hwang's SQUAMOID program (r=0.51), not BASALOID
(r=0.29). Since the TNBC persister hallmark is basal keratins, and the keratins
sit in Squamoid, that program had to be tested too.

Usage:
    python scripts/aim2_level1_all.py
"""
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
from scipy.stats import hypergeom

ROOT = Path("/scratch/dineshkumar.de/pdac-atlas")
SIG = ROOT / "raw/signatures"
TAB = ROOT / "results/tables"; TAB.mkdir(parents=True, exist_ok=True)
H5AD = ROOT / "raw/hwang/geo/GSE202051_totaldata-final-toshare.h5ad"
DIFF = (SIG / "tnbc/AP1_Multi_Chemopersistence_TNBC/Output/Objects/hg38/PDX/"
        "RNA/Common_Analysis/Differential_Analysis_PDX.csv")

# universe = genes measurable in BOTH datasets
a = ad.read_h5ad(H5AD, backed="r")
d = pd.read_csv(DIFF)
U = set(map(str, a.var_names)) & set(d["Symbol"].dropna().astype(str))
print(f"universe: {len(U):,} genes\n")

persister = set((SIG / "tnbc_persister_genes.txt").read_text().split()) & U
down = set((SIG / "tnbc_persister_down_genes.txt").read_text().split()) & U
print(f"TNBC persister UP   : {len(persister)} genes in universe")
print(f"TNBC persister DOWN : {len(down)} genes in universe\n")

# every cNMF program file written by extract_cnmf_programs.py
files = sorted(p for p in SIG.glob("*.txt")
               if p.stem.startswith(("malignant_", "fibroblast_")))
print(f"testing {len(files)} programs\n")


def test(sig, label):
    rows = []
    for f in files:
        prog = set(f.read_text().split()) & U
        if len(prog) < 20:
            continue
        ov = sig & prog
        exp = len(sig) * len(prog) / len(U)
        p = hypergeom.sf(len(ov) - 1, len(U), len(sig), len(prog))
        group = ("state" if f.stem.startswith("malignant_state") else
                 "lineage" if f.stem.startswith("malignant_lineage") else
                 "fibroblast")
        rows.append(dict(
            direction=label, group=group,
            program=f.stem.replace("malignant_state_", "")
                          .replace("malignant_lineage_", "")
                          .replace("fibroblast_", "CAF:"),
            n_prog=len(prog), overlap=len(ov), expected=round(exp, 1),
            fold=round(len(ov) / exp, 2) if exp else np.nan, p_raw=p))
    r = pd.DataFrame(rows).sort_values("p_raw").reset_index(drop=True)
    # Benjamini-Hochberg
    m = len(r)
    r["q_fdr"] = (r["p_raw"] * m / (r.index + 1)).cummin().clip(upper=1.0)
    r["sig"] = np.where(r.q_fdr < 0.05, "*", "")
    return r


up_res = test(persister, "persister_UP")
dn_res = test(down, "persister_DOWN")
res = pd.concat([up_res, dn_res], ignore_index=True)
res.to_csv(TAB / "aim2_level1_all_programs.csv", index=False)

pd.set_option("display.width", 200)
for label, r in [("PERSISTER UP (836 genes)", up_res),
                 ("PERSISTER DOWN (308 genes)", dn_res)]:
    print("=" * 86)
    print(label, " - all programs, BH-corrected")
    print("=" * 86)
    print(r[["group", "program", "n_prog", "overlap", "expected", "fold",
             "p_raw", "q_fdr", "sig"]].to_string(
                 index=False, float_format=lambda v: f"{v:.4g}"))
    print()

print("""
WHAT CHANGED AND WHY
  Testing all 18 programs rather than 5 chosen in advance removes the
  selective-testing objection, at the cost of a stricter correction.
  Programs surviving q<0.05 here are the defensible claims.
  The DOWN set is a specificity control: the TNBC persister state represses
  cholesterol synthesis, which has no obvious reason to align with any PDAC
  malignant program. Widespread DOWN hits would suggest the method finds
  overlap everywhere and the UP result means less.
""")
