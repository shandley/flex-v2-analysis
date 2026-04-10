# %% [markdown]
# # 02 - Guide Assignment
#
# Assign CRISPR guides to cells and classify perturbation status.
#
# **Input**: QC'd AnnData from notebook 01
# **Output**: AnnData with guide assignments in .obs

# %%
from pathlib import Path

import scanpy as sc

from flex_v2_analysis.perturbation import (
    assign_guides_pertpy,
    assign_guides_threshold,
    summarize_perturbations,
)

# %% [markdown]
# ## Load QC'd data

# %%
RESULTS_DIR = Path("../results/02_guides")
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

adata = sc.read("../results/01_qc/adata_qc.h5ad")
print(f"Loaded: {adata.n_obs:,} cells")

# %% [markdown]
# ## Method 1: Simple threshold assignment
#
# Good for initial exploration. Assigns the guide with highest UMI count
# to each cell, requiring a minimum of 3 UMIs.

# %%
adata = assign_guides_threshold(adata, min_umis=3, max_guides=1)
summary = summarize_perturbations(adata)
print(summary.to_string(index=False))

# %% [markdown]
# ## Method 2: pertpy Mixscape (experimental)
#
# Uses pertpy's reimplementation of Mixscape to classify cells as
# perturbed, escaped, or non-targeting. More sophisticated than simple
# thresholding but has not been validated on Flex v2 data.
#
# **Uncomment and validate against threshold results before relying on this.**

# %%
# adata = assign_guides_pertpy(adata)

# %% [markdown]
# ## Visualize guide assignments

# %%
sc.pl.umap(adata, color="guide_id", save="_guide_assignment.pdf")

# %% [markdown]
# ## Guide assignment quality
#
# Check the distribution of guide assignments.
# Good screens should have:
# - Low unassigned rate (<20%)
# - Low multiplet rate (<5%)
# - Roughly even distribution across targeting guides

# %%
summary = summarize_perturbations(adata)
n_unassigned = int(summary[summary["guide_id"] == "unassigned"]["n_cells"].sum())
n_multiplet = int(summary[summary["guide_id"] == "multiplet"]["n_cells"].sum())
n_assigned = adata.n_obs - n_unassigned - n_multiplet

print(f"Assigned:   {n_assigned:,} ({100*n_assigned/adata.n_obs:.1f}%)")
print(f"Unassigned: {n_unassigned:,} ({100*n_unassigned/adata.n_obs:.1f}%)")
print(f"Multiplet:  {n_multiplet:,} ({100*n_multiplet/adata.n_obs:.1f}%)")

# %% [markdown]
# ## Save

# %%
out_path = RESULTS_DIR / "adata_guides.h5ad"
adata.write(out_path)
print(f"Saved to {out_path}")
