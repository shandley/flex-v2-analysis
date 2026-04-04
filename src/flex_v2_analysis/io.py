"""I/O utilities for loading Cell Ranger multi outputs from Flex v2 CRISPR screens."""

from pathlib import Path

import anndata as ad
import pandas as pd
import scanpy as sc


def load_cellranger_multi(
    outs_dir: Path,
    sample_id: str | None = None,
) -> ad.AnnData:
    """Load Cell Ranger multi output for a single sample.

    Expects the standard cellranger multi output structure:
      outs_dir/per_sample_outs/<sample_id>/count/sample_filtered_feature_bc_matrix/

    If sample_id is None, loads the first sample found.

    Returns an AnnData with GEX in .X and CRISPR guide counts in .obsm['crispr'].
    """
    per_sample = outs_dir / "per_sample_outs"
    if sample_id is None:
        samples = [d.name for d in per_sample.iterdir() if d.is_dir()]
        if not samples:
            raise FileNotFoundError(f"No sample directories found in {per_sample}")
        sample_id = samples[0]

    matrix_dir = per_sample / sample_id / "count" / "sample_filtered_feature_bc_matrix"
    if not matrix_dir.exists():
        raise FileNotFoundError(f"Matrix directory not found: {matrix_dir}")

    adata = sc.read_10x_mtx(matrix_dir, gex_only=False)

    # Split GEX and CRISPR features
    is_gex = adata.var["feature_types"] == "Gene Expression"
    is_crispr = adata.var["feature_types"] == "CRISPR Guide Capture"

    gex = adata[:, is_gex].copy()
    if is_crispr.sum() > 0:
        crispr = adata[:, is_crispr].copy()
        gex.obsm["crispr"] = pd.DataFrame(
            crispr.X.toarray() if hasattr(crispr.X, "toarray") else crispr.X,
            index=gex.obs_names,
            columns=crispr.var_names,
        )

    gex.obs["sample_id"] = sample_id
    return gex


def load_multi_samples(
    outs_dir: Path,
    sample_ids: list[str] | None = None,
) -> ad.AnnData:
    """Load and concatenate multiple samples from a cellranger multi run.

    If sample_ids is None, loads all samples found.
    """
    per_sample = outs_dir / "per_sample_outs"
    if sample_ids is None:
        sample_ids = sorted(d.name for d in per_sample.iterdir() if d.is_dir())

    adatas = []
    for sid in sample_ids:
        adata = load_cellranger_multi(outs_dir, sid)
        adatas.append(adata)

    combined = ad.concat(adatas, join="outer", label="sample_id", keys=sample_ids)
    return combined


def load_feature_reference(path: Path) -> pd.DataFrame:
    """Load a feature reference CSV (as produced by flex-crispr design)."""
    return pd.read_csv(path)
