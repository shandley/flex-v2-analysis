"""Flex v2-specific QC dashboard.

Goes beyond standard scRNA-seq QC to assess probe-specific metrics,
guide capture efficiency, sample barcode demultiplexing, and multiplet
rates specific to the Flex v2 platform.
"""

from dataclasses import dataclass, field
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd


@dataclass
class FlexQCReport:
    """Comprehensive QC report for a Flex v2 CRISPR screen."""

    # Dataset info
    dataset_name: str = ""
    n_cells_raw: int = 0
    n_cells_filtered: int = 0
    n_genes: int = 0
    n_guides: int = 0

    # GEX QC
    median_genes_per_cell: float = 0.0
    median_umis_per_cell: float = 0.0
    median_pct_mito: float = 0.0
    pct_cells_filtered: float = 0.0

    # Flex-specific: probe detection
    n_genes_in_probe_set: int = 0
    median_probes_detected: float = 0.0
    pct_zero_count_genes: float = 0.0  # Genes with 0 counts in all cells

    # Guide capture QC
    guide_capture_rate: float = 0.0  # % cells with >= 1 guide
    median_guide_umis: float = 0.0  # Among cells with guide
    pct_single_guide: float = 0.0  # Cells with exactly 1 guide
    pct_multi_guide: float = 0.0  # Cells with 2+ guides
    pct_no_guide: float = 0.0
    n_targeting_guides: int = 0
    n_nontargeting_guides: int = 0
    n_target_genes: int = 0
    guide_representation_cv: float = 0.0  # CV of per-guide cell counts

    # Per-guide stats
    guide_stats: pd.DataFrame = field(default_factory=pd.DataFrame)

    # Warnings
    warnings: list[str] = field(default_factory=list)
    passes_qc: bool = True


def compute_flex_qc(
    adata: ad.AnnData,
    feature_ref: pd.DataFrame | None = None,
    min_guide_umis: int = 3,
    dataset_name: str = "",
) -> FlexQCReport:
    """Compute comprehensive Flex v2 QC metrics.

    Args:
        adata: AnnData with GEX in .X and CRISPR counts in .obsm['crispr']
        feature_ref: Feature reference DataFrame (from Cell Ranger or flex-crispr design)
        min_guide_umis: Minimum UMIs to call a guide as detected
        dataset_name: Label for the report
    """
    report = FlexQCReport(dataset_name=dataset_name)

    # --- GEX metrics ---
    report.n_cells_raw = adata.n_obs
    report.n_genes = adata.n_vars

    # Ensure QC metrics exist
    if "n_genes_by_counts" not in adata.obs.columns:
        adata.var["mt"] = adata.var_names.str.startswith("MT-")
        import scanpy as sc
        sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)

    report.median_genes_per_cell = float(np.median(adata.obs["n_genes_by_counts"]))
    report.median_umis_per_cell = float(np.median(adata.obs["total_counts"]))
    report.median_pct_mito = float(np.median(adata.obs["pct_counts_mt"]))

    # Flex-specific: probe detection
    report.n_genes_in_probe_set = adata.n_vars
    gene_sums = np.asarray(adata.X.sum(axis=0)).flatten() if hasattr(adata.X, "sum") else adata.X.sum(axis=0)
    report.pct_zero_count_genes = round(100 * float((gene_sums == 0).sum()) / len(gene_sums), 1)

    # --- Guide capture metrics ---
    if "crispr" in adata.obsm:
        crispr_df = adata.obsm["crispr"]
        detected = crispr_df >= min_guide_umis
        n_guides_per_cell = detected.sum(axis=1)
        has_guide = n_guides_per_cell > 0

        report.n_guides = crispr_df.shape[1]
        report.guide_capture_rate = round(100 * float(has_guide.mean()), 1)
        report.pct_no_guide = round(100 * float((n_guides_per_cell == 0).mean()), 1)
        report.pct_single_guide = round(100 * float((n_guides_per_cell == 1).mean()), 1)
        report.pct_multi_guide = round(100 * float((n_guides_per_cell >= 2).mean()), 1)

        if has_guide.any():
            max_umis = crispr_df.max(axis=1)
            report.median_guide_umis = float(np.median(max_umis[has_guide]))

        # Per-guide stats
        guide_cell_counts = detected.sum(axis=0)
        guide_total_umis = crispr_df.sum(axis=0)
        report.guide_stats = pd.DataFrame({
            "guide": crispr_df.columns,
            "cells_detected": guide_cell_counts.values,
            "total_umis": guide_total_umis.values,
            "detection_rate": (guide_cell_counts / len(crispr_df)).values,
        })

        if guide_cell_counts.mean() > 0:
            report.guide_representation_cv = round(
                float(guide_cell_counts.std() / guide_cell_counts.mean()), 2
            )

        # Feature reference info
        if feature_ref is not None:
            crispr_ref = feature_ref[feature_ref["feature_type"] == "CRISPR Guide Capture"]
            report.n_targeting_guides = int((crispr_ref["target_gene_id"] != "Non-Targeting").sum())
            report.n_nontargeting_guides = int((crispr_ref["target_gene_id"] == "Non-Targeting").sum())
            report.n_target_genes = int(
                crispr_ref[crispr_ref["target_gene_id"] != "Non-Targeting"]["target_gene_id"].nunique()
            )

    # --- QC warnings ---
    if report.guide_capture_rate < 50:
        report.warnings.append(f"Low guide capture rate: {report.guide_capture_rate}% (expected >70%)")
        report.passes_qc = False

    if report.median_genes_per_cell < 500:
        report.warnings.append(f"Low median genes/cell: {report.median_genes_per_cell:.0f} (expected >1000 for Flex)")
        report.passes_qc = False

    if report.median_pct_mito > 5:
        report.warnings.append(f"High mito content: {report.median_pct_mito:.1f}% (Flex typically <1%)")

    if report.pct_multi_guide > 30:
        report.warnings.append(f"High multi-guide rate: {report.pct_multi_guide}% (may indicate high MOI or multiplets)")
    elif report.pct_multi_guide > 10:
        report.warnings.append(f"Elevated multi-guide rate: {report.pct_multi_guide}% (review MOI expectations for your library)")

    if report.guide_representation_cv > 2.0:
        report.warnings.append(f"Uneven guide representation (CV={report.guide_representation_cv})")

    if report.pct_zero_count_genes > 50:
        report.warnings.append(f"{report.pct_zero_count_genes}% of probe set genes have zero counts")

    return report


def format_qc_report(report: FlexQCReport) -> str:
    """Format a QC report as a readable text summary."""
    lines = [
        f"Flex v2 CRISPR Screen QC Report: {report.dataset_name}",
        "=" * 60,
        "",
        "Gene Expression",
        "-" * 40,
        f"  Cells:                {report.n_cells_raw:,}",
        f"  Genes (probe set):    {report.n_genes:,}",
        f"  Median genes/cell:    {report.median_genes_per_cell:.0f}",
        f"  Median UMIs/cell:     {report.median_umis_per_cell:.0f}",
        f"  Median %mito:         {report.median_pct_mito:.2f}%",
        f"  Zero-count genes:     {report.pct_zero_count_genes}%",
        "",
        "CRISPR Guide Capture",
        "-" * 40,
        f"  Total guides:         {report.n_guides:,}",
        f"  Targeting guides:     {report.n_targeting_guides:,}",
        f"  Non-targeting guides: {report.n_nontargeting_guides:,}",
        f"  Target genes:         {report.n_target_genes:,}",
        f"  Guide capture rate:   {report.guide_capture_rate}%",
        f"  Single-guide cells:   {report.pct_single_guide}%",
        f"  Multi-guide cells:    {report.pct_multi_guide}%",
        f"  No-guide cells:       {report.pct_no_guide}%",
        f"  Median guide UMIs:    {report.median_guide_umis:.0f}",
        f"  Guide repr. CV:       {report.guide_representation_cv}",
    ]

    if report.warnings:
        lines.extend(["", "Warnings", "-" * 40])
        for w in report.warnings:
            lines.append(f"  ⚠ {w}")

    status = "PASS" if report.passes_qc else "FAIL"
    lines.extend(["", f"Overall QC: {status}"])

    return "\n".join(lines) + "\n"


def write_qc_report(report: FlexQCReport, output_dir: Path) -> dict[str, Path]:
    """Write QC report and guide stats to files."""
    output_dir.mkdir(parents=True, exist_ok=True)

    # Text report
    report_path = output_dir / "flex_qc_report.txt"
    report_path.write_text(format_qc_report(report))

    # Guide stats CSV
    guide_stats_path = output_dir / "guide_stats.csv"
    if len(report.guide_stats) > 0:
        report.guide_stats.to_csv(guide_stats_path, index=False)

    return {"report": report_path, "guide_stats": guide_stats_path}
