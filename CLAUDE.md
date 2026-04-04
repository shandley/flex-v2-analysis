# flex-v2-analysis

Downstream analysis pipeline for 10X Flex v2 CRISPR screens in neuronal cell lines.

## Setup

```bash
cd flex_v2_analysis
uv sync
```

## Pipeline notebooks (run in order)

| Notebook | Purpose | Key tools |
|----------|---------|-----------|
| `01_qc_and_preprocessing.py` | Load Cell Ranger output, QC, normalize | Scanpy |
| `02_guide_assignment.py` | Assign guides to cells, classify perturbation status | pertpy Mixscape, threshold |
| `03_differential_expression.py` | DE per perturbation, pathway enrichment | Scanpy rank_genes_groups, GSEApy |
| `04_sceptre_analysis.py` | Export for SCEPTRE (R), formal association testing | SCEPTRE (R), scipy.io |

## Module structure

- `src/flex_v2_analysis/io.py` — Load Cell Ranger multi outputs, split GEX/CRISPR
- `src/flex_v2_analysis/qc.py` — GEX QC + guide capture assessment
- `src/flex_v2_analysis/perturbation.py` — Guide assignment (threshold + pertpy)
- `src/flex_v2_analysis/differential.py` — DE and enrichment wrappers

## Notes

- Notebooks are percent-format Python files (open as notebooks in VS Code / JupyterLab)
- pyright is set to `basic` mode (Scanpy/AnnData have incomplete type stubs)
- SCEPTRE (R) is the gold standard for perturbation-gene association — use it for publication results
- pertpy Mixscape is faster and Python-native — good for exploration
- Results go in `results/` (gitignored), data in `data/` (gitignored)
