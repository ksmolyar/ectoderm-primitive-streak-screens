# western_blot_quantification

Western blot quantification of SPOP and NANOG after SPOP knockdown (Fig. 3H-I).

| File | Description |
|---|---|
| `western_blot_quantification.py` | Quantifies one blot: background correction, vinculin normalization, scaling to Control hPSC, two-way ANOVA with Bonferroni-corrected comparisons, and plot (mean ± SD). |
| `data_exported_from_fiji/SPOP_upon_SPOP_KD.csv` | Fiji band measurements, SPOP blot (Fig. 3H). |
| `data_exported_from_fiji/NANOG_upon_SPOP_KD.csv` | Fiji band measurements, NANOG blot, 5-minute exposure (Fig. 3I). |

Samples: Control and SPOP CRISPRi knockdown in hPSCs and ectoderm (6 h), n = 3 biological replicates each (12 lanes). Vinculin is the loading control. The same workflow was run on each blot separately.

## Running

```
python western_blot_quantification.py data_exported_from_fiji/SPOP_upon_SPOP_KD.csv --protein SPOP
python western_blot_quantification.py data_exported_from_fiji/NANOG_upon_SPOP_KD.csv --protein NANOG
```

Each run writes to `output/`: a Prism-layout data table, per-lane values, statistics and the plot (PNG and PDF).

Requires Python 3 with pandas, numpy, scipy, statsmodels, matplotlib and seaborn.
