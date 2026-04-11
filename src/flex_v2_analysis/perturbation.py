"""Perturbation analysis workflows for Flex v2 CRISPR screens.

This module provides guide assignment and perturbation analysis:
- Threshold-based assignment: simple, tested, good for exploration
- pertpy Mixscape: experimental, not yet validated on Flex data
- SCEPTRE (R): recommended for formal association testing (see notebook 04)
"""

import anndata as ad
import numpy as np
import pandas as pd


def assign_guides_threshold(
    adata: ad.AnnData,
    min_umis: int = 3,
    max_guides: int = 1,
) -> ad.AnnData:
    """Assign guides to cells using a simple UMI threshold.

    Cells with more than max_guides detected are labeled as 'multiplet'.
    Cells with no guide above threshold are labeled as 'unassigned'.

    Note: max_guides=1 means any cell with 2+ detected guides is labeled
    'multiplet' and excluded from downstream DE. For high-MOI libraries
    this may discard a large fraction of cells. Set max_guides higher if
    your library design expects multiple guides per cell.

    Adds 'guide_id' column to .obs.
    """
    if "crispr" not in adata.obsm:
        raise ValueError("No CRISPR data in adata.obsm['crispr']")

    crispr_df = adata.obsm["crispr"]
    detected = crispr_df >= min_umis

    n_detected = detected.sum(axis=1)

    guide_ids: list[str] = []
    for idx in range(len(adata)):
        n = int(n_detected.iloc[idx])
        if n == 0:
            guide_ids.append("unassigned")
        elif n > max_guides:
            guide_ids.append("multiplet")
        else:
            # Take the guide with highest UMI count
            row = crispr_df.iloc[idx]
            top_guide = str(row[detected.iloc[idx]].idxmax())
            guide_ids.append(top_guide)

    adata.obs["guide_id"] = guide_ids
    adata.obs["guide_id"] = adata.obs["guide_id"].astype("category")

    return adata


def assign_guides_pertpy(
    adata: ad.AnnData,
    control_label: str = "Non-Targeting",
) -> ad.AnnData:
    """Assign guides using pertpy's Mixscape implementation.

    EXPERIMENTAL: This function has not been validated on Flex v2 data.
    The default parameters may not be appropriate for all libraries.
    Requires pertpy >= 0.9.

    Args:
        adata: AnnData with 'guide_id' in .obs (from threshold assignment).
        control_label: Label used for non-targeting control guides in .obs['guide_id'].
            Defaults to "Non-Targeting". Must match the actual control label in your data.

    Classifies cells as perturbed, non-perturbed (escaped), or
    non-targeting. Use threshold assignment for initial exploration
    and validate Mixscape results before relying on them.
    """
    import pertpy as pt

    # pertpy expects guide counts in a specific format
    # Set up the perturbation object
    mix = pt.tl.Mixscape()
    mix.perturbation_signature(adata, "guide_id", control_label)
    mix.mixscape(adata, "guide_id", control_label)

    return adata


def summarize_perturbations(adata: ad.AnnData) -> pd.DataFrame:
    """Summarize perturbation assignment statistics.

    Returns a DataFrame with per-guide counts and percentages.
    """
    if "guide_id" not in adata.obs.columns:
        raise ValueError("Run guide assignment first (assign_guides_threshold or assign_guides_pertpy)")

    counts = adata.obs["guide_id"].value_counts()
    df = pd.DataFrame({
        "guide_id": counts.index.astype(str),
        "n_cells": counts.values,
        "pct": np.round(100 * counts.values / len(adata), 2),
    })
    return df.sort_values("n_cells", ascending=False).reset_index(drop=True)
