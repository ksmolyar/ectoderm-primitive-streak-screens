# sublibrary_screens

Secondary CRISPRi screens with the 2,250-gene sublibrary.

The top-scoring genes from the genome-wide screens were re-screened with a focused sgRNA sublibrary, repeating the genome-wide workflow: transduction, differentiation, intracellular staining, FACS into marker-high and marker-low bins, and sgRNA sequencing. Samples were undifferentiated hPSCs, and ectoderm and primitive streak at 12, 18 and 24 h, each from two independent differentiations. The sgRNAs in the sublibrary are listed in table S6.

This folder compares the sublibrary phenotypes with the genome-wide phenotypes that nominated the genes.

| File | Description |
|---|---|
| `sublibrary_screens.py` | Runs the analyses below. |
| `data_gene_phenotypes/sublibrary_gene_phenotypes.csv` | Gene-level sublibrary phenotypes, one column per screen and differentiation (`<screen>_rep1`, `<screen>_rep2`). Screens are `hPSC`, `Ecto_12h/18h/24h` and `PS_12h/18h/24h`. Empty cells are screens in which the gene had too few reads to be scored. |

The matching genome-wide phenotypes are read from [`../supplementary_data/TableS1_Genomewide_screen_phenotypes.csv`](../supplementary_data/).

A gene's phenotype is the mean of its three sgRNAs with the largest absolute phenotype, as in the genome-wide screens. Sign conventions also follow the genome-wide screens: hPSC, log<sub>2</sub>(NANOG low/high); ectoderm, log<sub>2</sub>(NANOG high/low); primitive streak, log<sub>2</sub>(BRACHYURY low/high). Positive values mark genes required for that cell identity. The script averages each screen's two differentiations, keeping genes scored in both.

## Analyses

| Analysis (output name) | Content | Statistics |
|---|---|---|
| `correlation_sublibrary_vs_genome_wide` | Correlation of gene-level phenotypes between every sublibrary and genome-wide screen, over the genes scored in both. Rows and columns are ordered by hierarchical clustering (average linkage, 1 − Pearson r). The table gives the full matrix. | Pearson correlation |
| `primitive_streak_18h_sublibrary_vs_genome_wide` | Sublibrary against genome-wide gene-level phenotype at 18 h of primitive streak differentiation, with known regulators and genes followed up in this study highlighted | — |
| `ectoderm_18h_sublibrary_vs_genome_wide` | The same for ectoderm | — |
| `sublibrary_vs_genome_wide_correlations.csv` | Number of genes, Pearson r and p for the seven matched screen pairs | Pearson correlation |

## Running

```
python sublibrary_screens.py
```

Writes the tables, and a PDF and PNG per analysis, to `output/`.

Requires Python 3 with pandas, numpy, scipy, matplotlib and seaborn.
