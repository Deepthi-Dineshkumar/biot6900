"""
BIOT 6900 Capstone — Aim 1, configured for GSE202051
Hwang et al. 2022 · run on a compute node

CONFIGURED FROM THE REAL FILE (2026-12-08 inspection):
  patient        -> 'pid'            (U* = untreated, T* = treated)
  cell type      -> 'Level 2 Annotation'  ('Malignant' == 64,538 cells)
  treatment      -> 'treatment_status'    (8 levels, NOT binary - see CAVEAT 1)
  .X             -> already log-normalised (max 7.58, non-integral) -> no log1p
  layers['counts'] -> present -> scVI is valid IF integral (STAGE A verifies)

Usage:
    srun --partition=short --cpus-per-task=8 --mem=64G --time=04:00:00 --pty /bin/bash
    conda activate /scratch/$USER/conda-envs/pdac-atlas
    python aim1_atlas.py --stage A      # fast checks, run first
    python aim1_atlas.py --stage B      # subset + integrate + cluster
    python aim1_atlas.py --stage C      # score programs + patient-level test
"""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse
from scipy.stats import mannwhitneyu

# ---------------------------------------------------------------- config
ROOT   = Path("/scratch/dineshkumar.de/pdac-atlas")
H5AD   = ROOT / "raw/hwang/geo/GSE202051_totaldata-final-toshare.h5ad"
OUT    = ROOT / "processed/aim1"; OUT.mkdir(parents=True, exist_ok=True)
GENES  = ROOT / "raw/signatures"          # nrp_genes.txt etc. go here
sc.settings.figdir = OUT
sc.settings.n_jobs = 8
SEED = 0
np.random.seed(SEED)

PATIENT   = "pid"
CELLTYPE  = "Level 2 Annotation"
MALIGNANT = "Malignant"          # exact match, not substring
TREATMENT = "treatment_status"
UNTREATED = "Untreated"          # exact match

# CAVEAT 1 - the treated arm is heterogeneous:
#   CRT 72,638 | CRTl 18,546 (+losartan) | CRTx 11,653 | CRTn 5,656 (+nivolumab)
#   RT 2,921 (radiation only) | GART 2,753 | CRTln 1,857
# Two comparisons are run and BOTH are reported:
#   primary    = Untreated vs CRT only     (cleanest, single regimen)
#   secondary  = Untreated vs all treated  (matches the published framing)
PRIMARY_TREATED = ["CRT"]


# ---------------------------------------------------------------- stage A
def stage_a():
    """Fast checks. Decides scVI vs Harmony and whether the design is testable."""
    a = sc.read_h5ad(H5AD, backed="r")

    # --- is layers['counts'] really raw integer counts? ---
    c = a.layers["counts"][:300]
    c = c.toarray() if sparse.issparse(c) else np.asarray(c)
    integral = np.allclose(c, np.round(c))
    print(f"counts layer: integral={integral}  max={c.max():.1f}  "
          f"rowsum[:3]={c.sum(1)[:3]}")
    print("-> scVI VALID" if integral and c.max() > 50 else
          "-> scVI INVALID, use Harmony. Record this in the README.")

    # --- patient x treatment design ---
    obs = a.obs[[PATIENT, TREATMENT, CELLTYPE, "response"]].copy()
    design = (obs.drop_duplicates([PATIENT, TREATMENT])
              .groupby(TREATMENT, observed=True)[PATIENT].nunique())
    print("\npatients per treatment group:\n", design)
    print("total patients:", obs[PATIENT].nunique())

    # --- malignant cells per patient: the real power constraint ---
    mal = obs[obs[CELLTYPE] == MALIGNANT]
    per_pt = (mal.groupby([PATIENT, TREATMENT], observed=True)
              .size().rename("n_malignant").reset_index())
    per_pt["untreated"] = per_pt[TREATMENT] == UNTREATED
    per_pt.to_csv(OUT / "malignant_cells_per_patient.csv", index=False)
    print("\nmalignant cells per patient:")
    print(per_pt.groupby("untreated")["n_malignant"].describe()[
        ["count", "min", "50%", "max"]])
    for thr in (30, 50, 100):
        k = per_pt[per_pt.n_malignant >= thr]
        print(f"  >={thr:3d} cells: {(~k.untreated).sum():2d} treated, "
              f"{k.untreated.sum():2d} untreated")
    # CAVEAT 2 - patients, not cells, are the unit of replication. If either
    # arm drops below ~10 patients at the chosen threshold, the comparison is
    # underpowered and must be reported as such.

    # --- all cell types per patient: decides Aim 3 (CellChat vs fallback) ---
    ct = (a.obs.groupby([PATIENT, CELLTYPE], observed=True)
          .size().unstack(fill_value=0))
    ct.to_csv(OUT / "celltype_counts_per_patient.csv")
    print("\nAim 3 check - patients with >=20 cells of each sender type:")
    for t in ["Macrophage", "CAF", "myCAF", "Dendritic", "Malignant"]:
        if t in ct.columns:
            print(f"  {t:12s} {(ct[t] >= 20).sum():2d}/{len(ct)} patients")
    # CAVEAT 3 - if Macrophage clears <60% of patients, per-patient CellChat
    # is unstable -> switch Aim 3 to the ligand/receptor score fallback.

    # --- response is a confounder, not just metadata ---
    print("\nresponse x treatment (Hwang reported NRP tracks response):")
    print(pd.crosstab(a.obs[TREATMENT], a.obs["response"]))
    # CAVEAT 4 - NRP enrichment in treated tumours may partly track degree of
    # response rather than treatment per se. Stratify or state the limitation.


# ---------------------------------------------------------------- stage B
def stage_b():
    """Subset malignant cells, integrate, cluster."""
    a = sc.read_h5ad(H5AD, backed="r")
    mask = (a.obs[CELLTYPE] == MALIGNANT).values
    print(f"malignant: {mask.sum():,}")
    mal = a[mask].to_memory()
    del a

    # .X is already log-normalised -> do NOT log1p again.
    x = mal.X[:200]; x = x.toarray() if sparse.issparse(x) else np.asarray(x)
    assert x.max() < 50, "X looks un-logged; re-check before proceeding."
    mal.raw = mal

    sc.pp.highly_variable_genes(mal, n_top_genes=2000, batch_key=PATIENT)
    print("HVGs:", int(mal.var.highly_variable.sum()))

    c = mal.layers["counts"][:300]
    c = c.toarray() if sparse.issparse(c) else np.asarray(c)
    use_scvi = np.allclose(c, np.round(c)) and c.max() > 50

    if use_scvi:
        import scvi
        scvi.settings.seed = SEED
        hv = mal[:, mal.var.highly_variable].copy()
        scvi.model.SCVI.setup_anndata(hv, layer="counts", batch_key=PATIENT)
        m = scvi.model.SCVI(hv, n_latent=30)
        m.train(early_stopping=True)
        mal.obsm["X_latent"] = m.get_latent_representation()
        m.save(str(OUT / "scvi_model"), overwrite=True)
        method = "scVI"
    else:
        # CAVEAT 5 - obsm['X_harmony'] in the file was computed on ALL cell
        # types. It is wrong for malignant-only structure; recompute here.
        hv = mal[:, mal.var.highly_variable].copy()
        sc.pp.scale(hv, max_value=10)
        sc.tl.pca(hv, n_comps=30, random_state=SEED)
        mal.obsm["X_pca"] = hv.obsm["X_pca"]
        sc.external.pp.harmony_integrate(mal, key=PATIENT)
        mal.obsm["X_latent"] = mal.obsm["X_pca_harmony"]
        method = "Harmony"
    print("integration:", method)

    sc.pp.neighbors(mal, use_rep="X_latent", n_neighbors=15, random_state=SEED)
    sc.tl.leiden(mal, resolution=0.5, key_added="state",
                 flavor="igraph", n_iterations=2, random_state=SEED)
    sc.tl.umap(mal, random_state=SEED)

    # Did integration work, or are clusters just patients?
    mix = pd.crosstab(mal.obs["state"], mal.obs[PATIENT])
    frac = (mix.max(axis=1) / mix.sum(axis=1)).round(2)
    print("\nmax single-patient fraction per cluster:\n", frac)
    print("CAVEAT 6 - clusters >0.80 are patient-driven, not biological states.")

    mal.uns["aim1_method"] = method
    mal.write_h5ad(OUT / "malignant_integrated.h5ad")
    print("saved ->", OUT / "malignant_integrated.h5ad")


# ---------------------------------------------------------------- stage C
def stage_c():
    """Score programs and run the patient-level test."""
    mal = sc.read_h5ad(OUT / "malignant_integrated.h5ad")

    # Moffitt classical/basal scores already exist in obs from the authors.
    # We recompute from gene lists so all three programs are scored identically
    # -- mixing the authors' scaling with ours would not be comparable.
    def load(name):
        p = GENES / f"{name}_genes.txt"
        if not p.exists():
            raise FileNotFoundError(
                f"{p} missing. Export from Hwang 2022 supplementary cNMF tables. "
                "Do NOT substitute a guessed marker list.")
        return [g.strip() for g in p.read_text().split("\n") if g.strip()]

    programs = {n: load(n) for n in ("classical", "basal", "nrp")}
    for name, genes in programs.items():
        present = [g for g in genes if g in mal.raw.var_names]
        print(f"{name}: {len(present)}/{len(genes)} genes map")
        if len(present) < 0.5 * len(genes):
            print("  CAVEAT 7 - under half map. Check symbol convention "
                  "(var has an 'ensg' column; the index should be symbols).")
        sc.tl.score_genes(mal, present, score_name=f"{name}_score",
                          ctrl_size=max(50, len(present)), use_raw=True,
                          random_state=SEED)

    # Sanity: our Moffitt-equivalent scores should track the authors' columns.
    for ours, theirs in [("classical_score", "Moffitt_classical"),
                         ("basal_score", "Moffitt_basal")]:
        if theirs in mal.obs:
            r = np.corrcoef(mal.obs[ours], mal.obs[theirs])[0, 1]
            print(f"check {ours} vs {theirs}: r={r:.2f}")
            # r below ~0.5 means the gene lists or scaling differ -> investigate
            # before trusting the NRP score, which has no published column here.

    mal.obs["assigned_state"] = (
        mal.obs[[f"{n}_score" for n in programs]].idxmax(axis=1)
        .str.replace("_score", ""))
    # CAVEAT 8 - argmax labels every cell even when all scores are low. The
    # continuous scores are the quantitative result; this label is for plots.

    sc.pl.umap(mal, color=["state", TREATMENT, "assigned_state"]
               + [f"{n}_score" for n in programs],
               save="_malignant_states.png", show=False)

    # ---- patient-level test, both comparisons ----
    pp = (mal.obs.groupby([PATIENT, TREATMENT], observed=True)
          .agg(n=("nrp_score", "size"),
               nrp=("nrp_score", "mean"),
               classical=("classical_score", "mean"),
               basal=("basal_score", "mean"),
               frac_nrp=("assigned_state", lambda s: (s == "nrp").mean()))
          .reset_index())
    pp.to_csv(OUT / "per_patient_scores.csv", index=False)

    MIN_CELLS = 50
    k = pp[pp.n >= MIN_CELLS]
    unt = k[k[TREATMENT] == UNTREATED]
    for label, trt in [("primary (CRT only)", k[k[TREATMENT].isin(PRIMARY_TREATED)]),
                       ("secondary (all treated)", k[k[TREATMENT] != UNTREATED])]:
        print(f"\n--- {label}: {len(trt)} treated vs {len(unt)} untreated ---")
        if len(trt) < 5 or len(unt) < 5:
            print("  too few patients - report as underpowered, do not test.")
            continue
        for metric in ("nrp", "frac_nrp"):
            t, u = trt[metric], unt[metric]
            stat, p = mannwhitneyu(t, u, alternative="greater")
            r = (2 * stat) / (len(t) * len(u)) - 1      # rank-biserial
            print(f"  {metric:9s} treated={t.median():.3f} "
                  f"untreated={u.median():.3f} p={p:.4f} effect r={r:+.2f}")
    # CAVEAT 9 - with ~18 vs ~25 patients this detects roughly a 0.85 SD effect
    # at 80% power. A null is "underpowered for small effects", not "no effect".

    mal.write_h5ad(OUT / "malignant_scored.h5ad")
    (OUT / "provenance.txt").write_text(
        f"method={mal.uns.get('aim1_method')}\nn_cells={mal.n_obs}\n"
        f"n_patients={mal.obs[PATIENT].nunique()}\nseed={SEED}\n"
        f"scanpy={sc.__version__}\n")
    print("\ndone ->", OUT)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--stage", choices=["A", "B", "C"], required=True)
    s = ap.parse_args().stage
    {"A": stage_a, "B": stage_b, "C": stage_c}[s]()
