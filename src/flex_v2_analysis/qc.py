"""Quality control functions for Flex v2 CRISPR screen data."""

import anndata as ad
import numpy as np
import scanpy as sc


def run_gex_qc(
    adata: ad.AnnData,
    min_genes: int = 200,
    max_genes: int = 8000,
    max_pct_mito: float = 5.0,
    min_counts: int = 500,
) -> ad.AnnData:
    """Standard GEX quality control for Flex v2 data.

    Flex data typically has very low mitochondrial reads (<1% for probe-based
    capture). The default max_pct_mito=5% is conservative for Flex -- most
    healthy Flex libraries will show <1%. Adjust thresholds based on your
    data's QC distributions before filtering.

    Adds QC metrics to .obs and filters cells.
    """
    adata.var["mt"] = adata.var_names.str.startswith("MT-")
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

    # Store pre-filter count
    n_before = adata.n_obs

    # Filter
    adata = adata[adata.obs["n_genes_by_counts"] >= min_genes, :].copy()
    adata = adata[adata.obs["n_genes_by_counts"] <= max_genes, :].copy()
    adata = adata[adata.obs["pct_counts_mt"] <= max_pct_mito, :].copy()
    adata = adata[adata.obs["total_counts"] >= min_counts, :].copy()

    n_after = adata.n_obs
    print(f"QC filtering: {n_before:,} → {n_after:,} cells ({n_before - n_after:,} removed)")

    return adata


def assess_guide_capture(adata: ad.AnnData, min_umis: int = 3) -> dict[str, object]:
    """Assess CRISPR guide capture quality.

    Returns a dict with key metrics:
    - cells_with_guide: number of cells with at least one guide detected
    - pct_cells_with_guide: percentage
    - median_guides_per_cell: among cells with any guide
    - guide_detection_rates: per-guide fraction of cells
    """
    if "crispr" not in adata.obsm:
        raise ValueError("No CRISPR data found in adata.obsm['crispr']")

    crispr_df = adata.obsm["crispr"]
    has_guide = (crispr_df >= min_umis).any(axis=1)
    n_guides_per_cell = (crispr_df >= min_umis).sum(axis=1)

    cells_with_guide = int(has_guide.sum())
    total_cells = len(has_guide)

    guide_rates = (crispr_df >= min_umis).mean(axis=0)

    return {
        "total_cells": total_cells,
        "cells_with_guide": cells_with_guide,
        "pct_cells_with_guide": round(100 * cells_with_guide / total_cells, 1) if total_cells > 0 else 0,
        "median_guides_per_cell": float(np.median(n_guides_per_cell[has_guide])) if cells_with_guide > 0 else 0,
        "guide_detection_rates": guide_rates.to_dict(),
    }
