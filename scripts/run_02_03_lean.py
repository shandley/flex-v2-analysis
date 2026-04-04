"""Lean guide assignment + DE pipeline. Loads h5, subsamples, runs in-memory."""

from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc

H5_PATH = Path("data/10x_flex_crispr_k562/count_filtered_feature_bc_matrix.h5")
FEATURE_REF = Path("data/10x_flex_crispr_k562/count_feature_reference.csv")
OUTPUT_DIR = Path("results/02_03_combined")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

SUBSAMPLE_N = 50_000  # Smaller subsample for disk/memory constraints

print("Loading and subsampling...")
adata = sc.read_10x_h5(str(H5_PATH), gex_only=False)
rng = np.random.default_rng(42)
idx = rng.choice(adata.n_obs, SUBSAMPLE_N, replace=False)
idx.sort()
adata = adata[idx].copy()

# Split
is_gex = adata.var["feature_types"] == "Gene Expression"
is_crispr = adata.var["feature_types"] == "CRISPR Guide Capture"
crispr_adata = adata[:, is_crispr].copy()
crispr_matrix = crispr_adata.X.toarray() if hasattr(crispr_adata.X, "toarray") else crispr_adata.X
crispr_df = pd.DataFrame(crispr_matrix, index=adata.obs_names, columns=crispr_adata.var_names)
adata = adata[:, is_gex].copy()
adata.var_names_make_unique()
print(f"GEX: {adata.n_obs:,} cells x {adata.n_vars:,} genes, {crispr_df.shape[1]:,} guides")

# Guide-to-gene mapping
feat_ref = pd.read_csv(FEATURE_REF)
crispr_ref = feat_ref[feat_ref["feature_type"] == "CRISPR Guide Capture"]
guide_to_gene = dict(zip(crispr_ref["id"].astype(str), crispr_ref["target_gene_name"].astype(str)))

# === Guide assignment ===
print("\nAssigning guides (min 3 UMIs)...")
detected = crispr_df >= 3
n_det = detected.sum(axis=1)
guide_ids = []
target_genes = []
for i in range(len(adata)):
    n = int(n_det.iloc[i])
    if n == 0:
        guide_ids.append("unassigned")
        target_genes.append("unassigned")
    else:
        top = str(crispr_df.iloc[i][detected.iloc[i]].idxmax())
        guide_ids.append(top)
        target_genes.append(guide_to_gene.get(top, "unknown"))

adata.obs["guide_id"] = pd.Categorical(guide_ids)
adata.obs["target_gene"] = pd.Categorical(target_genes)

n_assigned = (adata.obs["guide_id"] != "unassigned").sum()
print(f"Assigned: {n_assigned:,}/{adata.n_obs:,} ({100*n_assigned/adata.n_obs:.1f}%)")

gene_counts = adata.obs["target_gene"].value_counts()
targeting = gene_counts[~gene_counts.index.isin(["unassigned", "Non-Targeting", "Ignore", "unknown"])]
print(f"Unique target genes with cells: {len(targeting):,}")
print("Top 10:")
for g, c in targeting.head(10).items():
    print(f"  {g}: {c:,}")

# Save assignment summary
adata.obs[["guide_id", "target_gene"]].to_csv(OUTPUT_DIR / "guide_assignments.csv")

# === Normalize for DE ===
print("\nNormalizing...")
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

# === DE for top genes ===
print("\nRunning DE (top 15 target genes vs Non-Targeting)...")
valid = ~adata.obs["target_gene"].isin(["unassigned", "Ignore", "unknown"])
adata_de = adata[valid].copy()

min_cells = 20
testable = gene_counts[(gene_counts >= min_cells) & (~gene_counts.index.isin(["Non-Targeting", "unassigned", "Ignore", "unknown"]))].index.tolist()
genes_to_test = testable[:15]
print(f"Testing {len(genes_to_test)} genes...")

all_de = []
for i, gene_name in enumerate(genes_to_test):
    mask = adata_de.obs["target_gene"].isin([gene_name, "Non-Targeting"])
    sub = adata_de[mask].copy()
    try:
        sc.tl.rank_genes_groups(sub, groupby="target_gene", reference="Non-Targeting", method="wilcoxon", n_genes=100)
        de_df = sc.get.rank_genes_groups_df(sub, group=gene_name)
        de_df["perturbation"] = gene_name
        all_de.append(de_df)
        n_sig = (de_df["pvals_adj"] < 0.05).sum()
        n_cells = (sub.obs["target_gene"] == gene_name).sum()
        print(f"  [{i+1}/{len(genes_to_test)}] {gene_name}: {n_cells} cells, {n_sig} sig genes")
    except Exception as e:
        print(f"  [{i+1}/{len(genes_to_test)}] {gene_name}: FAILED ({e})")

if all_de:
    combined = pd.concat(all_de, ignore_index=True)
    combined.to_csv(OUTPUT_DIR / "de_results.csv", index=False)
    total_sig = (combined["pvals_adj"] < 0.05).sum()
    print(f"\nDE complete: {len(all_de)} perturbations tested, {total_sig:,} total sig genes")
    print(f"Saved → {OUTPUT_DIR / 'de_results.csv'}")

print("\nDone!")
