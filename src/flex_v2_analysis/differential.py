"""Differential expression and pathway analysis for CRISPR perturbations."""

import anndata as ad
import pandas as pd
import scanpy as sc


def de_perturbation_vs_control(
    adata: ad.AnnData,
    perturbation_col: str = "guide_id",
    control_label: str = "Non-Targeting",
    method: str = "wilcoxon",
    n_genes: int = 250,
) -> dict[str, pd.DataFrame]:
    """Run differential expression for each perturbation vs control.

    Returns a dict mapping perturbation name -> DE results DataFrame.
    """
    results: dict[str, pd.DataFrame] = {}

    perturbations = [
        p for p in adata.obs[perturbation_col].unique()
        if p not in (control_label, "unassigned", "multiplet")
    ]

    for pert in perturbations:
        mask = adata.obs[perturbation_col].isin([pert, control_label])
        sub = adata[mask].copy()

        sc.tl.rank_genes_groups(
            sub,
            groupby=perturbation_col,
            reference=control_label,
            method=method,
            n_genes=n_genes,
        )

        de_df = sc.get.rank_genes_groups_df(sub, group=pert)
        results[str(pert)] = de_df

    return results


def run_enrichment(
    de_results: dict[str, pd.DataFrame],
    gene_sets: str = "GO_Biological_Process_2023",
    pval_threshold: float = 0.05,
    log2fc_threshold: float = 0.5,
) -> dict[str, pd.DataFrame]:
    """Run gene set enrichment on DE results using GSEApy.

    Filters DE genes by p-value and log2FC, then runs enrichr.
    Returns a dict mapping perturbation -> enrichment results.
    """
    import gseapy as gp

    enrichment_results: dict[str, pd.DataFrame] = {}

    for pert, de_df in de_results.items():
        # Filter significant genes
        sig = de_df[
            (de_df["pvals_adj"] < pval_threshold)
            & (de_df["logfoldchanges"].abs() > log2fc_threshold)
        ]

        if len(sig) < 5:
            continue

        gene_list = sig["names"].tolist()

        try:
            enr = gp.enrichr(
                gene_list=gene_list,
                gene_sets=gene_sets,
                organism="Human",
                outdir=None,
            )
            enrichment_results[pert] = enr.results
        except Exception:
            # GSEApy can fail on small gene lists or network issues
            continue

    return enrichment_results
