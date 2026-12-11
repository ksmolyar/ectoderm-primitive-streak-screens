# C2BBe1

Bulk RNA-seq of CRISPRi knockdowns in C2BBe1 colorectal carcinoma cells.

CRISPRi C2BBe1 cells carried two non-targeting control sgRNAs, or two sgRNAs each against UBE2Z, UBA6 or CTNNB1, with n = 3 replicates per sgRNA. RNA was collected after 5, 9, 11 or 16 days of knockdown and sequenced by Plasmidsaurus. Differential expression between knockdown and control sgRNAs was computed in the Plasmidsaurus pipeline with edgeR (negative binomial GLM, quasi-likelihood F-test, Benjamini–Hochberg FDR).

| File | Description |
|---|---|
| `C2BBe1_RNA-seq.py` | Runs all analyses below. |
| `data/DE_UBE2Z_KD_day9.csv`, `DE_UBA6_KD_day16.csv`, `DE_UBE2Z_KD_day5.csv`, `DE_CTNNB1_KD_day5.csv` | edgeR results for each knockdown vs control sgRNAs (both sgRNAs per target) |
| `data/DE_CTNNB1_sgRNA2_KD_day5.csv` | edgeR results for CTNNB1 sgRNA 2 alone, the stronger knockdown |
| `data/GSEA_Hallmark_UBE2Z_KD_day9.csv` | Preranked GSEA of UBE2Z knockdown (day 9) against the MSigDB Hallmark collection |
| `data/CPM_day5.csv`, `data/CPM_day11.csv` | Counts per million for each sample, for the genes plotted. Columns are `<target>_sg<1/2>_rep<n>`. |
| `data/WNT_targets_curated_Wnt_homepage.csv` | 117 curated WNT/β-catenin target genes from the Wnt Homepage (wnt.stanford.edu/target_genes) |

## Analysis

| Analysis (output name) | Content | Statistics |
|---|---|---|
| `C2BBe1_WNT_target_set` | Curated WNT targets significantly downregulated by CTNNB1 knockdown (day 5; FDR < 0.05): the C2BBe1 WNT target set (41 genes) | edgeR FDR |
| `volcano_UBE2Z_KD_day9_WNT` | UBE2Z knockdown (day 9), WNT target set highlighted | Two-sided Fisher's exact test: WNT targets among significantly downregulated genes (FDR < 0.05, log2FC < −0.25) |
| `volcano_UBE2Z_KD_day9_markers` | As above, stem/progenitor and enterocyte markers highlighted | edgeR FDR |
| `volcano_CTNNB1_KD_day5_WNT` | CTNNB1 knockdown (day 5), WNT target set highlighted | edgeR FDR |
| `volcano_UBA6_KD_day16_WNT` | UBA6 knockdown (day 16), WNT target set highlighted | edgeR FDR |
| `UBE2Z_vs_CTNNB1_KD_day5` | log2FC of UBE2Z knockdown vs CTNNB1 knockdown (sgRNA 2), day 5, matched by Ensembl ID | Pearson correlation |
| `GSEA_Hallmark_UBE2Z_KD_day9` | Selected Hallmark gene sets with FDR < 0.01 | GSEA FDR |
| `knockdown_CPM_day5` | UBE2Z, UBA6 and CTNNB1 expression for each sgRNA; mean ± SEM, n = 3 | — |
| `WNT_target_heatmap_day11` | C2BBe1 WNT target set, log2FC per sgRNA vs control (day 11) | — |
| `marker_heatmap_day5`, `marker_heatmap_day11` | Stem/progenitor and enterocyte markers, log2FC per sgRNA vs control | — |

Volcano plots show −log10(FDR), with dashed lines at FDR = 0.05 and |log2FC| = 0.25. Heatmap values are log2((mean CPM of the sgRNA's replicates + 1) / (mean CPM of all control replicates + 1)).

## Running

```
python C2BBe1_RNA-seq.py
```

Writes the plots (PDF and PNG) and tables to `output/`.

Requires Python 3 with pandas, numpy, scipy, matplotlib and adjustText.
