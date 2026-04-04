"""Run notebook 01 QC pipeline on 10X Flex CRISPR K562 dataset.

Subsamples to 100k cells to fit in memory, then runs full QC.
"""

from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

H5_PATH = Path("data/10x_flex_crispr_k562/count_filtered_feature_bc_matrix.h5")
FEATURE_REF_PATH = Path("data/10x_flex_crispr_k562/count_feature_reference.csv")
OUTPUT_DIR = Path("results/01_qc")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

SUBSAMPLE_N = 100_000  # Subsample for memory; set to None for full dataset

sc.settings.verbosity = 2
sc.settings.figdir = str(OUTPUT_DIR)

# --- Load ---
print("=" * 60)
print("Loading h5 file...")
adata = sc.read_10x_h5(str(H5_PATH), gex_only=False)
print(f"Loaded: {adata.n_obs:,} cells x {adata.n_vars:,} features")

# Subsample if needed
if SUBSAMPLE_N and adata.n_obs > SUBSAMPLE_N:
    print(f"Subsampling to {SUBSAMPLE_N:,} cells...")
    rng = np.random.default_rng(42)
    idx = rng.choice(adata.n_obs, SUBSAMPLE_N, replace=False)
    idx.sort()
    adata = adata[idx].copy()
    print(f"  Subsampled: {adata.n_obs:,} cells")

# Split GEX / CRISPR
is_gex = adata.var["feature_types"] == "Gene Expression"
is_crispr = adata.var["feature_types"] == "CRISPR Guide Capture"
print(f"  Gene Expression: {is_gex.sum():,}")
print(f"  CRISPR Guide Capture: {is_crispr.sum():,}")

# Extract CRISPR counts
print("Extracting CRISPR counts...")
crispr_adata = adata[:, is_crispr].copy()
crispr_matrix = crispr_adata.X.toarray() if hasattr(crispr_adata.X, "toarray") else crispr_adata.X
crispr_df = pd.DataFrame(crispr_matrix, index=adata.obs_names, columns=crispr_adata.var_names)

# Subset to GEX
adata = adata[:, is_gex].copy()
adata.var_names_make_unique()
adata.obsm["crispr"] = crispr_df
print(f"\nGEX: {adata.n_obs:,} cells x {adata.n_vars:,} genes")
print(f"CRISPR: {crispr_df.shape[1]:,} guides")

# --- QC metrics ---
print("\n" + "=" * 60)
print("Computing QC metrics...")
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

print("\nQC Summary (pre-filter):")
print(f"  Median genes/cell: {np.median(adata.obs['n_genes_by_counts']):.0f}")
print(f"  Mean genes/cell:   {np.mean(adata.obs['n_genes_by_counts']):.0f}")
print(f"  Median UMIs/cell:  {np.median(adata.obs['total_counts']):.0f}")
print(f"  Mean UMIs/cell:    {np.mean(adata.obs['total_counts']):.0f}")
print(f"  Median %mito:      {np.median(adata.obs['pct_counts_mt']):.2f}%")
print(f"  Mean %mito:        {np.mean(adata.obs['pct_counts_mt']):.2f}%")

for col in ["n_genes_by_counts", "total_counts", "pct_counts_mt"]:
    vals = adata.obs[col]
    print(f"\n  {col}:")
    print(f"    min={vals.min():.1f}  Q1={vals.quantile(0.25):.1f}  "
          f"median={vals.median():.1f}  Q3={vals.quantile(0.75):.1f}  max={vals.max():.1f}")

# --- CRISPR guide capture QC ---
print("\n" + "=" * 60)
print("CRISPR Guide Capture QC:")
MIN_GUIDE_UMIS = 3
has_guide = (crispr_df >= MIN_GUIDE_UMIS).any(axis=1)
n_guides_per_cell = (crispr_df >= MIN_GUIDE_UMIS).sum(axis=1)

print(f"  Min UMI threshold: {MIN_GUIDE_UMIS}")
print(f"  Cells with guide:  {has_guide.sum():,} / {len(has_guide):,} ({100*has_guide.mean():.1f}%)")
print(f"  Median guides/cell (detected): {np.median(n_guides_per_cell[has_guide]):.0f}")
print(f"  Cells with 0 guides: {(n_guides_per_cell == 0).sum():,} ({100*(n_guides_per_cell == 0).mean():.1f}%)")
print(f"  Cells with 1 guide:  {(n_guides_per_cell == 1).sum():,} ({100*(n_guides_per_cell == 1).mean():.1f}%)")
print(f"  Cells with 2+ guides: {(n_guides_per_cell >= 2).sum():,} ({100*(n_guides_per_cell >= 2).mean():.1f}%)")

# Per-guide detection rates
guide_detection = (crispr_df >= MIN_GUIDE_UMIS).mean(axis=0)
print(f"\n  Per-guide detection rates:")
print(f"    Median: {guide_detection.median():.4f}")
print(f"    Mean:   {guide_detection.mean():.4f}")
print(f"    Min:    {guide_detection.min():.4f}")
print(f"    Max:    {guide_detection.max():.4f}")

# Guide metadata
feat_ref = pd.read_csv(FEATURE_REF_PATH)
crispr_ref = feat_ref[feat_ref["feature_type"] == "CRISPR Guide Capture"]
n_targeting = (crispr_ref["target_gene_id"] != "Non-Targeting").sum()
n_nt = (crispr_ref["target_gene_id"] == "Non-Targeting").sum()
n_target_genes = crispr_ref[crispr_ref["target_gene_id"] != "Non-Targeting"]["target_gene_id"].nunique()
print(f"\n  Guide library: {n_targeting:,} targeting, {n_nt:,} non-targeting, {n_target_genes:,} target genes")

# --- Filter ---
print("\n" + "=" * 60)
print("Filtering cells...")
n_before = adata.n_obs
adata = adata[adata.obs["n_genes_by_counts"] >= 200, :].copy()
adata = adata[adata.obs["n_genes_by_counts"] <= 8000, :].copy()
adata = adata[adata.obs["pct_counts_mt"] <= 20.0, :].copy()
adata = adata[adata.obs["total_counts"] >= 500, :].copy()
n_after = adata.n_obs
print(f"  {n_before:,} → {n_after:,} cells ({n_before - n_after:,} removed, {100*(n_before-n_after)/n_before:.1f}%)")

# --- Normalize ---
print("\n" + "=" * 60)
print("Normalizing...")
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
print(f"  HVGs: {adata.var['highly_variable'].sum():,}")

adata.raw = adata
sc.pp.scale(adata, max_value=10)

print("Computing PCA...")
sc.tl.pca(adata, svd_solver="arpack")
print("Computing neighbors...")
sc.pp.neighbors(adata)
print("Computing UMAP...")
sc.tl.umap(adata)

# --- Save ---
print("\n" + "=" * 60)
out_path = OUTPUT_DIR / "adata_qc.h5ad"
adata.write(out_path)
print(f"Saved: {adata.n_obs:,} cells x {adata.n_vars:,} genes → {out_path}")

# Write QC summary
summary_path = OUTPUT_DIR / "qc_summary.txt"
with open(summary_path, "w") as f:
    f.write("Flex v2 CRISPR Screen QC Summary\n")
    f.write("Dataset: 10X 1.2M K562 GEM-X Flex CRISPRi\n")
    f.write(f"Subsampled: {SUBSAMPLE_N:,} cells\n" if SUBSAMPLE_N else "Full dataset\n")
    f.write("=" * 50 + "\n\n")
    f.write(f"Pre-filter cells:  {n_before:,}\n")
    f.write(f"Post-filter cells: {n_after:,}\n")
    f.write(f"Genes:             {adata.n_vars:,}\n")
    f.write(f"CRISPR guides:     {crispr_df.shape[1]:,}\n")
    f.write(f"HVGs:              {adata.var['highly_variable'].sum():,}\n")
    f.write(f"\nGuide capture rate: {100*has_guide.mean():.1f}%\n")
    f.write(f"Single-guide:       {100*(n_guides_per_cell == 1).mean():.1f}%\n")
    f.write(f"Multi-guide:        {100*(n_guides_per_cell >= 2).mean():.1f}%\n")
    f.write(f"No guide:           {100*(n_guides_per_cell == 0).mean():.1f}%\n")
    f.write(f"\nTargeting guides:   {n_targeting:,}\n")
    f.write(f"Non-targeting:      {n_nt:,}\n")
    f.write(f"Target genes:       {n_target_genes:,}\n")
print(f"QC summary → {summary_path}")
print("\nDone!")
