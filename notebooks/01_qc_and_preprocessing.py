# %% [markdown]
# # 01 - QC and Preprocessing
#
# Flex v2 CRISPR screen: Quality control and preprocessing pipeline.
#
# This notebook works with two data sources:
# 1. **10X public dataset**: 1.2M K562 GEM-X Flex CRISPRi (downloaded h5)
# 2. **Your data**: Cell Ranger multi output directory (uncomment that section)
#
# **Output**: Filtered, normalized AnnData ready for perturbation analysis

# %%
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

# %% [markdown]
# ## Configuration

# %%
# --- Choose data source ---

# Option A: 10X public Flex CRISPR dataset (K562, 1.2M cells)
DATA_SOURCE = "10x_public"
H5_PATH = Path("../data/10x_flex_crispr_k562/count_filtered_feature_bc_matrix.h5")
FEATURE_REF_PATH = Path("../data/10x_flex_crispr_k562/count_feature_reference.csv")

# Option B: Your Cell Ranger multi output (uncomment and edit)
# DATA_SOURCE = "cellranger_multi"
# CELLRANGER_OUTS = Path("/path/to/cellranger/multi/outs")
# SAMPLE_ID = None  # None = first sample

OUTPUT_DIR = Path("../results/01_qc")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

# %%
sc.settings.verbosity = 2
sc.settings.figdir = str(OUTPUT_DIR)
sc.set_figure_params(dpi=100, frameon=False)

# %% [markdown]
# ## Load data

# %%
if DATA_SOURCE == "10x_public":
    # Load the h5 file with both GEX and CRISPR features
    adata = sc.read_10x_h5(str(H5_PATH), gex_only=False)
    print(f"Loaded: {adata.n_obs:,} cells x {adata.n_vars:,} features")

    # Split GEX and CRISPR
    is_gex = adata.var["feature_types"] == "Gene Expression"
    is_crispr = adata.var["feature_types"] == "CRISPR Guide Capture"
    print(f"  Gene Expression features: {is_gex.sum():,}")
    print(f"  CRISPR Guide Capture features: {is_crispr.sum():,}")

    # Extract CRISPR counts before subsetting to GEX
    if is_crispr.sum() > 0:
        crispr_adata = adata[:, is_crispr].copy()
        crispr_matrix = crispr_adata.X.toarray() if hasattr(crispr_adata.X, "toarray") else crispr_adata.X
        crispr_df = pd.DataFrame(
            crispr_matrix,
            index=adata.obs_names,
            columns=crispr_adata.var_names,
        )

    # Subset to GEX only
    adata = adata[:, is_gex].copy()
    adata.var_names_make_unique()

    # Store CRISPR counts in obsm
    if is_crispr.sum() > 0:
        adata.obsm["crispr"] = crispr_df

    print(f"\nGEX AnnData: {adata.n_obs:,} cells x {adata.n_vars:,} genes")
    if "crispr" in adata.obsm:
        print(f"CRISPR guides stored in adata.obsm['crispr']: {adata.obsm['crispr'].shape[1]:,} guides")

# else:
#     # Option B: Cell Ranger multi output
#     from flex_v2_analysis.io import load_cellranger_multi
#     adata = load_cellranger_multi(CELLRANGER_OUTS, SAMPLE_ID)

# %% [markdown]
# ## GEX Quality Control
#
# **Flex-specific notes:**
# - Flex probe-based data typically has very low mitochondrial content (~0.3%)
# - Gene detection is limited to the probe set (~18-39K genes)
# - No ambient RNA contamination (probes only hybridize inside fixed cells)

# %%
# Calculate QC metrics
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

print("QC Summary (pre-filter):")
print(f"  Median genes/cell: {np.median(adata.obs['n_genes_by_counts']):.0f}")
print(f"  Median UMIs/cell:  {np.median(adata.obs['total_counts']):.0f}")
print(f"  Median %mito:      {np.median(adata.obs['pct_counts_mt']):.2f}%")

# %%
sc.pl.violin(adata, ["n_genes_by_counts", "total_counts", "pct_counts_mt"], multi_panel=True, save="_qc_pre.pdf")

# %%
# Scatter plots for QC
sc.pl.scatter(adata, x="total_counts", y="n_genes_by_counts", color="pct_counts_mt", save="_qc_scatter.pdf")

# %% [markdown]
# ## Filter cells
#
# Adjust thresholds based on violin plots above.
# Flex data is typically cleaner than standard scRNA-seq.

# %%
n_before = adata.n_obs

# --- EDIT THRESHOLDS AS NEEDED ---
MIN_GENES = 200
MAX_GENES = 8000
MAX_PCT_MITO = 20.0  # Very permissive for Flex — usually <1%
MIN_COUNTS = 500

adata = adata[adata.obs["n_genes_by_counts"] >= MIN_GENES, :].copy()
adata = adata[adata.obs["n_genes_by_counts"] <= MAX_GENES, :].copy()
adata = adata[adata.obs["pct_counts_mt"] <= MAX_PCT_MITO, :].copy()
adata = adata[adata.obs["total_counts"] >= MIN_COUNTS, :].copy()

n_after = adata.n_obs
print(f"Filtered: {n_before:,} → {n_after:,} cells ({n_before - n_after:,} removed, {100*(n_before-n_after)/n_before:.1f}%)")

# %%
sc.pl.violin(adata, ["n_genes_by_counts", "total_counts", "pct_counts_mt"], multi_panel=True, save="_qc_post.pdf")

# %% [markdown]
# ## CRISPR Guide Capture QC

# %%
if "crispr" in adata.obsm:
    # Subset CRISPR df to match filtered cells
    crispr_filtered = adata.obsm["crispr"]

    MIN_GUIDE_UMIS = 3
    has_guide = (crispr_filtered >= MIN_GUIDE_UMIS).any(axis=1)
    n_guides_per_cell = (crispr_filtered >= MIN_GUIDE_UMIS).sum(axis=1)

    print(f"Guide capture QC (min {MIN_GUIDE_UMIS} UMIs):")
    print(f"  Cells with guide:    {has_guide.sum():,} / {len(has_guide):,} ({100*has_guide.mean():.1f}%)")
    print(f"  Median guides/cell:  {np.median(n_guides_per_cell[has_guide]):.0f}")
    print(f"  Max guides/cell:     {n_guides_per_cell.max()}")

    # Load feature reference for guide metadata
    if FEATURE_REF_PATH.exists():
        feat_ref = pd.read_csv(FEATURE_REF_PATH)
        crispr_ref = feat_ref[feat_ref["feature_type"] == "CRISPR Guide Capture"]
        n_targeting = (crispr_ref["target_gene_id"] != "Non-Targeting").sum()
        n_nt = (crispr_ref["target_gene_id"] == "Non-Targeting").sum()
        print(f"\n  Targeting guides:     {n_targeting:,}")
        print(f"  Non-targeting guides: {n_nt:,}")

# %% [markdown]
# ## Normalization and dimensionality reduction

# %%
# Standard preprocessing
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# HVG selection
sc.pp.highly_variable_genes(adata, min_mean=0.0125, max_mean=3, min_disp=0.5)
print(f"Highly variable genes: {adata.var['highly_variable'].sum():,}")

# %%
# Save raw counts for DE later
adata.raw = adata

# PCA, neighbors, UMAP
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, svd_solver="arpack")
sc.pp.neighbors(adata)
sc.tl.umap(adata)

# %%
sc.pl.umap(adata, color=["n_genes_by_counts", "total_counts", "pct_counts_mt"], save="_umap_qc.pdf")

# %% [markdown]
# ## Save

# %%
out_path = OUTPUT_DIR / "adata_qc.h5ad"
adata.write(out_path)
print(f"Saved: {adata.n_obs:,} cells x {adata.n_vars:,} genes → {out_path}")
