# hPSC_differentiation

Bulk RNA-seq of CRISPRi H1 hPSCs and their differentiation to ectoderm and primitive streak (24 h). Libraries were sequenced by Plasmidsaurus; each condition has n = 3 independent differentiations. Raw data and full expression matrices are in GEO.

| Script | Experiment | Data |
|---|---|---|
| `WT_vs_CRISPRi.py` | Wild-type vs CRISPRi H1 hPSCs, undifferentiated and after ectoderm or primitive streak differentiation | `data/CPM_WT_vs_CRISPRi.csv` (genes with CPM ≥ 1 in any sample) |
| `UBR_knockdown.py` | UBE2Z, UBR1, UBR2, UBR3 and UBR1 + UBR2 knockdown, primitive streak | `data/CPM_UBR_knockdown.csv`, `data/WNT_targets_primitive_streak_set.csv` |
| `cadherin_rescue.py` | CDH1 (E-CADHERIN) or CDH3 (P-CADHERIN) knockdown in UBE2Z−/− and UBE2Z+/+ cells, primitive streak | `data/CPM_cadherin_rescue.csv` |

Data files hold counts per million (CPM) for each sample; column names give condition and replicate.

## Analysis

| Analysis (output name) | Content | Statistics |
|---|---|---|
| `PCA_WT_vs_CRISPRi` | PCA of log2(CPM + 1), 500 most variable genes, each gene standardized | — |
| `marker_heatmap_WT_vs_CRISPRi` | Ectoderm, primitive streak and pluripotency markers, row z-scores of log2(CPM + 1); columns clustered (average linkage, Euclidean) | — |
| `WNT_targets_UBR_knockdown_heatmap` | Primitive streak WNT targets with lower mean expression after UBE2Z knockdown; log2FC vs control per condition. Knockdowns ordered by hierarchical clustering (average linkage, 1 − Pearson r) on all 26 genes of the WNT target set | — |
| `knockdown_UBE2Z_UBR` | Target mRNA relative to control; mean ± SEM | Two-sided Welch's t-test vs control, Holm–Šídák-corrected within each panel |
| `WNT_targets_UBE2Z-KO_cadherin_KD` | TBXT, DKK1, NKD1, log2FC vs control; mean ± SD | Two-sided Welch's t-test on CPM: control vs UBE2Z−/−, and UBE2Z−/− vs UBE2Z−/− with CDH1 or CDH3 knockdown; Holm–Šídák-corrected within each gene |
| `cadherin_knockdown_UBE2Z-WT` | CDH1 and CDH3 mRNA relative to control; mean ± SD | Two-sided Welch's t-test on CPM vs control, Holm–Šídák-corrected within each gene |
| `WNT_targets_UBE2Z-WT_cadherin_KD` | TBXT, SP5, DKK1, NKD1 after CDH1 or CDH3 knockdown in UBE2Z+/+ cells; mean ± SD | As above |

## Running

```
python WT_vs_CRISPRi.py
python UBR_knockdown.py
python cadherin_rescue.py
```

Each script writes its plots (PDF and PNG) and tables to `output/`.

Requires Python 3 with pandas, numpy, scipy, scikit-learn, matplotlib and seaborn.
