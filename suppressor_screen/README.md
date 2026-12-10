# suppressor_screen

TBXT suppressor screen in UBE2Z knockout cells.

UBE2Z−/− CRISPRi H1 hPSCs carrying the genome-wide hCRISPRi-v2 (top 5) sgRNA library were mixed with UBE2Z+/+ CRISPRi hPSCs carrying 44 barcoded non-targeting sgRNAs. The mixed population was differentiated to primitive streak for 24 h and sorted into the top and bottom 15% of BRACHYURY expression.

| File | Description |
|---|---|
| `suppressor_screen.py` | Scores sgRNAs and genes from the counts and makes both plots. |
| `data_sgRNA_counts/BRACHYURY_sort_sgRNA_counts.csv` | sgRNA read counts in the BRACHYURY-low and BRACHYURY-high populations, with target gene. `negative_control`, non-targeting sgRNAs in UBE2Z−/− cells; `UBE2Z+/+_control`, barcoded non-targeting sgRNAs in UBE2Z+/+ cells. sgRNAs with no reads in either population are omitted. |

## Scoring

1. Add a pseudocount of 1 to each count.
2. sgRNA phenotype = log2(BRACHYURY high / low). An sgRNA is kept if high + low ≥ 50 and each population has ≥ 2 counts.
3. Subtract the mean phenotype of the non-targeting sgRNAs in UBE2Z−/− cells.
4. Gene phenotype = mean of the 3 sgRNAs with the largest absolute phenotype, for genes with ≥ 3 sgRNAs passing the filter.
5. p-value: two-sided Mann–Whitney U test, those 3 sgRNAs vs all non-targeting sgRNAs.

Positive values mean the knockdown increases BRACHYURY expression, i.e. rescues the UBE2Z−/− defect.

## Outputs

| Output | Content |
|---|---|
| `gene_phenotypes.csv` | Phenotype, Mann–Whitney p and number of sgRNAs for every scored gene |
| `sgRNA_phenotypes.csv` | Phenotype of every sgRNA |
| `ranked_gene_phenotypes` | Genes ranked by phenotype with a zoom on the positive tail; E-, P- and N-cadherin highlighted |
| `sgRNA_phenotypes_selected_genes` | sgRNA phenotypes for the controls and selected genes. Control groups are shown as 5 randomly selected sgRNAs. Dotted lines, mean ± 2 SD of the non-targeting sgRNAs. |

## Running

```
python suppressor_screen.py
```

Writes all outputs to `output/`.

Requires Python 3 with pandas, numpy, scipy, matplotlib and seaborn.
