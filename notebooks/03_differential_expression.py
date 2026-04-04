# %% [markdown]
# # 03 - Differential Expression & Pathway Analysis
#
# Run DE for each perturbation vs non-targeting controls,
# then perform gene set enrichment.
#
# **Input**: AnnData with guide assignments from notebook 02
# **Output**: DE tables and enrichment results per perturbation

# %%
from pathlib import Path

import pandas as pd
import scanpy as sc

from flex_v2_analysis.differential import de_perturbation_vs_control, run_enrichment

# %%
RESULTS_DIR = Path("../results/03_de")
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

adata = sc.read("../results/02_guides/adata_guides.h5ad")
print(f"Loaded: {adata.n_obs:,} cells")

# %% [markdown]
# ## Differential Expression
#
# Wilcoxon rank-sum test for each perturbation vs Non-Targeting controls.
# For more rigorous testing, consider SCEPTRE (R package).

# %%
de_results = de_perturbation_vs_control(
    adata,
    perturbation_col="guide_id",
    control_label="Non-Targeting",
    method="wilcoxon",
    n_genes=250,
)

print(f"DE computed for {len(de_results)} perturbations")
for pert, df in de_results.items():
    n_sig = (df["pvals_adj"] < 0.05).sum()
    print(f"  {pert}: {n_sig} significant genes (FDR < 0.05)")

# %% [markdown]
# ## Save DE results

# %%
for pert, df in de_results.items():
    df.to_csv(RESULTS_DIR / f"de_{pert}.csv", index=False)

# Combine all into one table
all_de = pd.concat(
    [df.assign(perturbation=pert) for pert, df in de_results.items()],
    ignore_index=True,
)
all_de.to_csv(RESULTS_DIR / "de_all_perturbations.csv", index=False)
print(f"Saved DE results for {len(de_results)} perturbations to {RESULTS_DIR}")

# %% [markdown]
# ## Gene Set Enrichment
#
# Uses GSEApy enrichr to find enriched GO terms for each perturbation's
# significant DE genes.

# %%
enrichment = run_enrichment(
    de_results,
    gene_sets="GO_Biological_Process_2023",
    pval_threshold=0.05,
    log2fc_threshold=0.5,
)

print(f"Enrichment computed for {len(enrichment)} perturbations")
for pert, df in enrichment.items():
    n_sig = (df["Adjusted P-value"] < 0.05).sum()
    print(f"  {pert}: {n_sig} significant GO terms")

# %% [markdown]
# ## Save enrichment results

# %%
for pert, df in enrichment.items():
    df.to_csv(RESULTS_DIR / f"enrichment_{pert}.csv", index=False)

print(f"Saved to {RESULTS_DIR}")

# %% [markdown]
# ## Next steps
#
# For formal perturbation-gene association testing with proper calibration,
# use SCEPTRE (R). See notebook 04.
#
# For perturbation response prediction, see notebook 05 (CPA/GEARS).
# Note: 2025 benchmarks show DL methods don't consistently outperform
# linear baselines — always compare.
