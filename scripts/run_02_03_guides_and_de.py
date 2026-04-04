"""Run notebooks 02 (guide assignment) and 03 (DE) on K562 Flex CRISPR data."""

from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

INPUT_H5AD = Path("results/01_qc/adata_qc.h5ad")
FEATURE_REF = Path("data/10x_flex_crispr_k562/count_feature_reference.csv")
OUTPUT_02 = Path("results/02_guides")
OUTPUT_03 = Path("results/03_de")
OUTPUT_02.mkdir(parents=True, exist_ok=True)
OUTPUT_03.mkdir(parents=True, exist_ok=True)

# ============================================================
# NOTEBOOK 02: Guide Assignment
# ============================================================
print("=" * 60)
print("NOTEBOOK 02: Guide Assignment")
print("=" * 60)

print("Loading QC'd data...")
adata = sc.read(str(INPUT_H5AD))
print(f"Loaded: {adata.n_obs:,} cells x {adata.n_vars:,} genes")

if "crispr" not in adata.obsm:
    print("ERROR: No CRISPR data in adata.obsm['crispr']")
    raise SystemExit(1)

crispr_df: pd.DataFrame = adata.obsm["crispr"]
print(f"CRISPR guides: {crispr_df.shape[1]:,}")

# Load feature reference for guide-to-gene mapping
feat_ref = pd.read_csv(FEATURE_REF)
crispr_ref = feat_ref[feat_ref["feature_type"] == "CRISPR Guide Capture"].copy()
guide_to_gene: dict[str, str] = dict(zip(
    crispr_ref["id"].astype(str),
    crispr_ref["target_gene_name"].astype(str),
))

# --- Threshold-based guide assignment ---
print("\nAssigning guides (threshold method, min 3 UMIs)...")
MIN_UMIS = 3
detected = crispr_df >= MIN_UMIS
n_detected = detected.sum(axis=1)

guide_ids: list[str] = []
target_genes: list[str] = []

for idx in range(len(adata)):
    n = int(n_detected.iloc[idx])
    if n == 0:
        guide_ids.append("unassigned")
        target_genes.append("unassigned")
    elif n > 1:
        # Take guide with highest UMI count
        row = crispr_df.iloc[idx]
        top_guide = str(row[detected.iloc[idx]].idxmax())
        guide_ids.append(top_guide)
        target_genes.append(guide_to_gene.get(top_guide, "unknown"))
    else:
        row = crispr_df.iloc[idx]
        top_guide = str(row[detected.iloc[idx]].idxmax())
        guide_ids.append(top_guide)
        target_genes.append(guide_to_gene.get(top_guide, "unknown"))

adata.obs["guide_id"] = pd.Categorical(guide_ids)
adata.obs["target_gene"] = pd.Categorical(target_genes)

# Summary
print("\nGuide assignment summary:")
n_unassigned = (adata.obs["guide_id"] == "unassigned").sum()
n_assigned = adata.n_obs - n_unassigned
print(f"  Assigned:   {n_assigned:,} ({100*n_assigned/adata.n_obs:.1f}%)")
print(f"  Unassigned: {n_unassigned:,} ({100*n_unassigned/adata.n_obs:.1f}%)")

# Target gene distribution
gene_counts = adata.obs["target_gene"].value_counts()
n_nt = int(gene_counts.get("Non-Targeting", 0))
n_ignore = int(gene_counts.get("Ignore", 0))
n_targeting = n_assigned - n_nt - n_ignore - int(gene_counts.get("unknown", 0))
print(f"\n  Targeting:     {n_targeting:,}")
print(f"  Non-Targeting: {n_nt:,}")
print(f"  Ignore:        {n_ignore:,}")

# Top targeted genes
targeting_genes = gene_counts[~gene_counts.index.isin(
    ["unassigned", "Non-Targeting", "Ignore", "unknown"]
)]
print(f"\n  Unique target genes with cells: {len(targeting_genes):,}")
print(f"  Top 10 targeted genes:")
for gene_name, count in targeting_genes.head(10).items():
    print(f"    {gene_name}: {count:,} cells")

# Save guide assignment summary (skip h5ad to save disk space)
guide_summary = adata.obs[["guide_id", "target_gene"]].value_counts().reset_index(name="n_cells")
guide_summary.to_csv(OUTPUT_02 / "guide_assignment_summary.csv", index=False)
print(f"\nSaved guide summary → {OUTPUT_02 / 'guide_assignment_summary.csv'}")

# ============================================================
# NOTEBOOK 03: Differential Expression
# ============================================================
print("\n" + "=" * 60)
print("NOTEBOOK 03: Differential Expression")
print("=" * 60)

# Filter to cells with targeting or NT guides only
valid_mask = ~adata.obs["target_gene"].isin(["unassigned", "Ignore", "unknown"])
adata_de = adata[valid_mask].copy()
print(f"Cells for DE: {adata_de.n_obs:,} (removed unassigned/Ignore)")

# Get genes with enough cells for DE
min_cells_per_gene = 20
gene_cell_counts = adata_de.obs["target_gene"].value_counts()
testable_genes = gene_cell_counts[
    (gene_cell_counts >= min_cells_per_gene)
    & (~gene_cell_counts.index.isin(["Non-Targeting"]))
].index.tolist()

print(f"Testable target genes (>= {min_cells_per_gene} cells): {len(testable_genes)}")

# Run DE for top genes (limit for speed)
MAX_GENES_TO_TEST = 20
genes_to_test = testable_genes[:MAX_GENES_TO_TEST]
print(f"Running DE for {len(genes_to_test)} genes vs Non-Targeting controls...")

# Use raw counts for DE
if adata_de.raw is not None:
    adata_de = adata_de.raw.to_adata()
    # Re-add the target_gene column
    adata_de.obs["target_gene"] = adata[valid_mask].obs["target_gene"].values

all_de: list[pd.DataFrame] = []

for i, gene_name in enumerate(genes_to_test):
    mask = adata_de.obs["target_gene"].isin([gene_name, "Non-Targeting"])
    sub = adata_de[mask].copy()

    try:
        sc.tl.rank_genes_groups(
            sub,
            groupby="target_gene",
            reference="Non-Targeting",
            method="wilcoxon",
            n_genes=100,
        )
        de_df = sc.get.rank_genes_groups_df(sub, group=gene_name)
        de_df["perturbation"] = gene_name
        all_de.append(de_df)

        n_sig = (de_df["pvals_adj"] < 0.05).sum()
        n_cells = (sub.obs["target_gene"] == gene_name).sum()
        if (i + 1) % 5 == 0 or i == 0:
            print(f"  [{i+1}/{len(genes_to_test)}] {gene_name}: {n_cells} cells, {n_sig} sig genes (FDR<0.05)")
    except Exception as e:
        print(f"  [{i+1}/{len(genes_to_test)}] {gene_name}: FAILED ({e})")

# Combine and save
if all_de:
    combined_de = pd.concat(all_de, ignore_index=True)
    combined_de.to_csv(OUTPUT_03 / "de_all_perturbations.csv", index=False)

    # Summary
    print(f"\nDE Summary:")
    print(f"  Perturbations tested: {len(all_de)}")
    sig_per_pert = combined_de.groupby("perturbation")["pvals_adj"].apply(lambda x: (x < 0.05).sum())
    print(f"  Total significant genes: {(combined_de['pvals_adj'] < 0.05).sum():,}")
    print(f"\n  Top perturbations by DE genes (FDR<0.05):")
    for pert, n_sig in sig_per_pert.sort_values(ascending=False).head(10).items():
        print(f"    {pert}: {n_sig}")

    print(f"\nSaved → {OUTPUT_03 / 'de_all_perturbations.csv'}")
else:
    print("No DE results produced.")

print("\nDone!")
