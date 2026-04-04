# flex-v2-analysis

Downstream analysis pipeline for 10X Genomics Flex v2 CRISPR screens.

Provides reusable Python modules and executable notebooks for the full analysis workflow: QC, guide assignment, differential expression, and SCEPTRE integration.

## Installation

```bash
git clone https://github.com/YOUR_ORG/flex-v2-analysis.git
cd flex-v2-analysis
uv sync
```

## Pipeline

Run notebooks in order (percent-format Python — open as notebooks in VS Code or JupyterLab):

| Notebook | Stage | Key Tools |
|----------|-------|-----------|
| `00_flex_qc_dashboard.py` | Flex-specific QC (probe detection, guide capture, multiplets) | flex_qc module |
| `01_qc_and_preprocessing.py` | Load Cell Ranger output, filter, normalize, embed | Scanpy |
| `02_guide_assignment.py` | Assign guides to cells, classify perturbation status | pertpy Mixscape |
| `03_differential_expression.py` | DE per perturbation, GO enrichment | Scanpy, GSEApy |
| `04_sceptre_analysis.py` | Export for SCEPTRE (R) formal association testing | scipy, SCEPTRE (R) |

## Modules

| Module | Purpose |
|--------|---------|
| `io.py` | Load Cell Ranger multi outputs, split GEX/CRISPR into AnnData |
| `qc.py` | Standard GEX QC with Flex-aware defaults |
| `flex_qc.py` | Flex v2-specific QC dashboard (probe metrics, guide capture, warnings) |
| `perturbation.py` | Guide assignment (UMI threshold + pertpy Mixscape) |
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

## QC Baselines (from 10X K562 Flex data)

| Metric | Value | Notes |
|--------|-------|-------|
| Median genes/cell | 3,495 | Probe set = 18,446 genes |
| Median UMIs/cell | 6,482 | |
| Median %mito | 0.15% | Flex is very clean vs standard scRNA-seq |
| Guide capture rate | 95.5% | |
| Single-guide cells | 57.7% | |

## SCEPTRE (R)

For formal perturbation-gene association testing, notebook 04 exports data for [SCEPTRE](https://timothy-barry.github.io/sceptre-book/) and provides complete R code. SCEPTRE is the only tool officially recommended by 10X Genomics for this purpose.

## License

MIT
