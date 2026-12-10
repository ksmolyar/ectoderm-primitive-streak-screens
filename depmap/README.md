# depmap

DepMap analysis of UBE2Z dependency in cancer cell lines.

| File | Description |
|---|---|
| `UBE2Z_depmap_analysis.py` | Runs all analyses and writes every n and test result to `output/depmap_statistics.csv`. |
| `data_downloaded_from_depmap/UBE2Z_gene_effect_26Q3.csv` | UBE2Z gene effect (CRISPR, Chronos) and OncoTree lineage for 1,361 cell lines. |
| `data_downloaded_from_depmap/UBE2Z_codependencies_26Q3.csv` | Genes and compounds whose profiles correlate with UBE2Z gene effect, with Benjamini–Hochberg q-values. |
| `data_downloaded_from_depmap/UBE2Z_vs_CTNNB1_gene_effect_26Q3.csv` | UBE2Z and CTNNB1 gene effect (CRISPR, Chronos) and OncoTree lineage. |
| `data_downloaded_from_depmap/Wnt_target_expression_26Q3.csv` | AXIN2, SP5 and LGR5 expression, log2(TPM+1). |

## Analysis

| Analysis (output name) | Content | Statistics |
|---|---|---|
| `UBE2Z_gene_effect_distribution` | Distribution of UBE2Z gene effect; lines with gene effect < −0.75 are classified as UBE2Z-dependent (80 of 1,361) | — |
| `UBE2Z_codependencies` | All genes with a positive correlation and q < 0.1 (n = 104), ranked by Pearson correlation; point size, −log10(q) | q-values as reported by DepMap |
| `WNT_target_expression_all_lines` | AXIN2, SP5 and LGR5 expression in UBE2Z-dependent vs remaining lines | Two-sided Mann–Whitney U test |
| `UBE2Z_vs_CTNNB1_all_lines` | UBE2Z vs CTNNB1 gene effect, all lines | Pearson correlation |
| `lineage_composition` | Lineage composition of UBE2Z-dependent vs remaining lines (lineages with ≥2 dependent lines) | Two-sided Fisher's exact test (Bowel) |
| `UBE2Z_vs_CTNNB1_by_lineage` | UBE2Z vs CTNNB1 gene effect, colorectal and non-colorectal lines | Pearson correlation |
| `WNT_target_expression_non_colorectal` | AXIN2, SP5 and LGR5 expression, non-colorectal lines only | Two-sided Mann–Whitney U test |

## Running

```
python UBE2Z_depmap_analysis.py
```

Writes one PDF and PNG per analysis and `depmap_statistics.csv` to `output/`.

Requires Python 3 with pandas, numpy, scipy, matplotlib and seaborn.

## Data source

All input files were downloaded from the DepMap portal (https://depmap.org/portal), release DepMap Public 26Q3+Score, and are redistributed under the CC BY 4.0 license. Gene effect scores are from the CRISPR (DepMap Public 26Q3+Score, Chronos) dataset; expression is from Expression (Short-read) Public 26Q3.

DepMap, Broad Institute. DepMap Public 26Q3+Score. https://depmap.org/portal
