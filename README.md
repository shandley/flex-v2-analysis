# flex-v2-analysis

Downstream analysis pipeline for 10X Genomics Flex v2 CRISPR screens.

Provides reusable Python modules and executable notebooks for the full analysis workflow: QC, guide assignment, differential expression, and SCEPTRE integration.

## Installation

```bash
git clone https://github.com/shandley/flex-v2-analysis.git
cd flex-v2-analysis
uv sync
```

## Pipeline

Run notebooks in order (percent-format Python -- open as notebooks in VS Code or JupyterLab):

| Notebook | Stage | Status |
|----------|-------|--------|
| `00_flex_qc_dashboard.py` | Flex-specific QC (probe detection, guide capture, multiplets) | Tested on K562 |
| `01_qc_and_preprocessing.py` | Load Cell Ranger output, filter, normalize, embed | Tested on K562 |
| `02_guide_assignment.py` | Assign guides to cells (UMI threshold) | Tested on K562 |
| `03_differential_expression.py` | DE per perturbation, GO enrichment | DE tested; enrichment untested |
| `04_sceptre_analysis.py` | Export + SCEPTRE (R) formal association testing | Validated on K562 (200k cells) |

## Modules

| Module | Purpose |
|--------|---------|
| `io.py` | Load Cell Ranger multi outputs, split GEX/CRISPR into AnnData |
| `qc.py` | Standard GEX QC with Flex-aware defaults |
| `flex_qc.py` | Flex v2-specific QC dashboard (probe metrics, guide capture, warnings) |
| `perturbation.py` | Guide assignment: threshold (tested) and pertpy Mixscape (experimental) |
| `differential.py` | Per-perturbation DE and GSEApy enrichment wrappers |

## Practice Data

The pipeline includes support for the 10X public dataset:

**1.2M K562 GEM-X Flex CRISPRi** (6,903 guides, 848 target genes)

Download:
```bash
mkdir -p data/10x_flex_crispr_k562
cd data/10x_flex_crispr_k562
curl -LO https://cf.10xgenomics.com/samples/cell-exp/9.0.0/16-plex_GEM-X_Flex_1M_human_K562_CRISPR_aggregate/16-plex_GEM-X_Flex_1M_human_K562_CRISPR_aggregate_count_filtered_feature_bc_matrix.h5
curl -LO https://cf.10xgenomics.com/samples/cell-exp/9.0.0/16-plex_GEM-X_Flex_1M_human_K562_CRISPR_aggregate/16-plex_GEM-X_Flex_1M_human_K562_CRISPR_aggregate_count_feature_reference.csv
```

## QC Baselines (from 10X K562 Flex data, 100k subsample)

| Metric | Value | Notes |
|--------|-------|-------|
| Median genes/cell | 3,495 | Probe set = 18,446 genes |
| Median UMIs/cell | 6,482 | |
| Median %mito | 0.15% | Flex is very clean vs standard scRNA-seq |
| Guide capture rate | 95.5% | |
| Single-guide cells | 57.7% | |
| Multi-guide cells | 37.8% | High MOI for this library; see note below |

## Validation

- Tested on a 100k-cell subsample of the 10X K562 dataset. QC, threshold guide assignment, and Wilcoxon DE run end-to-end.
- pertpy Mixscape is included but has not been validated on Flex data. It is commented out in the notebooks.
- SCEPTRE notebook (04) has been validated end-to-end on 200k K562 cells: 836 target genes tested, 122 significant at p<0.05, 35 after Bonferroni. Requires R with SCEPTRE 0.10.3+.
- GSEApy enrichment exists in code but has not been run on real data.
- QC defaults (min 200 genes, max 8000 genes, max 5% mito) are conservative. Flex data typically shows <1% mito. Inspect your distributions before filtering.
- `max_guides=1` in threshold assignment labels cells with 2+ guides as multiplets. This excluded 38% of K562 cells. If your library design expects MOI > 1, increase `max_guides`.
- Only 15 of 848 target genes were tested for DE in the K562 validation run.

## SCEPTRE (R)

For formal perturbation-gene association testing, notebook 04 exports data and provides validated R code for [SCEPTRE](https://timothy-barry.github.io/sceptre-book/). SCEPTRE is the only tool officially recommended by 10X Genomics for this purpose. The R pipeline has been validated end-to-end on the K562 dataset (200k cells, 836 target genes, 35 Bonferroni-significant hits).

## License

MIT
