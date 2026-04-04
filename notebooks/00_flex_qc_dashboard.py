# %% [markdown]
# # 00 - Flex v2 QC Dashboard
#
# Flex-specific quality control that goes beyond standard scRNA-seq QC.
# Run this BEFORE the main analysis pipeline to assess data quality.
#
# **Flex-specific metrics assessed:**
# - Probe detection rates (genes detected vs probe set size)
# - Guide capture efficiency and assignment rates
# - Guide representation uniformity
# - Multiplet estimates from barcode structure
# - Comparison to expected Flex QC baselines

# %%
from pathlib import Path

import pandas as pd
import scanpy as sc

from flex_v2_analysis.flex_qc import compute_flex_qc, format_qc_report, write_qc_report

# %% [markdown]
# ## Load data

# %%
# Option A: From saved h5ad (after running notebook 01)
# adata = sc.read("../results/01_qc/adata_qc.h5ad")

# Option B: Directly from h5 file
H5_PATH = Path("../data/10x_flex_crispr_k562/count_filtered_feature_bc_matrix.h5")
FEATURE_REF_PATH = Path("../data/10x_flex_crispr_k562/count_feature_reference.csv")

import numpy as np
adata = sc.read_10x_h5(str(H5_PATH), gex_only=False)

# Subsample for speed
rng = np.random.default_rng(42)
idx = rng.choice(adata.n_obs, min(100_000, adata.n_obs), replace=False)
idx.sort()
adata = adata[idx].copy()

# Split GEX/CRISPR
is_gex = adata.var["feature_types"] == "Gene Expression"
is_crispr = adata.var["feature_types"] == "CRISPR Guide Capture"

crispr_adata = adata[:, is_crispr].copy()
crispr_matrix = crispr_adata.X.toarray() if hasattr(crispr_adata.X, "toarray") else crispr_adata.X
crispr_df = pd.DataFrame(crispr_matrix, index=adata.obs_names, columns=crispr_adata.var_names)

adata = adata[:, is_gex].copy()
adata.var_names_make_unique()
adata.obsm["crispr"] = crispr_df

feat_ref = pd.read_csv(FEATURE_REF_PATH)
print(f"Loaded: {adata.n_obs:,} cells x {adata.n_vars:,} genes, {crispr_df.shape[1]:,} guides")

# %% [markdown]
# ## Run Flex QC

# %%
report = compute_flex_qc(adata, feat_ref, dataset_name="10X K562 Flex CRISPRi (100k subsample)")
print(format_qc_report(report))

# %% [markdown]
# ## Expected Flex v2 QC Baselines
#
# | Metric | Expected (Flex) | Standard scRNA-seq |
# |--------|----------------|--------------------|
# | Median genes/cell | 2,000-5,000 | 2,000-5,000 |
# | Median UMIs/cell | 5,000-15,000 | 5,000-20,000 |
# | %mito | <1% (chop-fix) | 5-15% |
# | Guide capture rate | >70% | >70% |
# | Single-guide cells | >60% | >60% |
# | Guide repr. CV | <1.5 | <1.5 |

# %% [markdown]
# ## Save QC report

# %%
OUTPUT_DIR = Path("../results/00_flex_qc")
paths = write_qc_report(report, OUTPUT_DIR)
print(f"Report: {paths['report']}")
print(f"Guide stats: {paths['guide_stats']}")

# %% [markdown]
# ## Warnings

# %%
if report.warnings:
    print("QC Warnings:")
    for w in report.warnings:
        print(f"  ⚠ {w}")
else:
    print("No QC warnings — data looks good!")

print(f"\nOverall QC: {'PASS' if report.passes_qc else 'FAIL'}")
