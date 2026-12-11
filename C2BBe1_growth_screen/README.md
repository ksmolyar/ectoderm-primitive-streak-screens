# C2BBe1_growth_screen

Arrayed CRISPRi growth assay in C2BBe1 colorectal carcinoma cells.

CRISPRi C2BBe1 cells were transduced at low MOI with GFP-expressing vectors carrying two non-targeting control sgRNAs, or two sgRNAs each against CTNNB1, UBE2Z or UBA6. Cells were transduced on day 0. The fraction of GFP⁺ (sgRNA-carrying) cells in each well was measured by flow cytometry on day 3 (baseline) and at each passage thereafter (days 6, 10 and 17). A knockdown that slows growth loses GFP⁺ cells relative to untransduced cells in the same well.

| File | Description |
|---|---|
| `C2BBe1_growth_screen.py` | Calculates relative sgRNA abundance and makes the plot. |
| `data_flow_cytometry/growth_CTNNB1_UBE2Z_UBA6_pct_GFP.csv` | %GFP⁺ (FlowJo gate scatter/singlets/BL1+) for every well: date, days after transduction, target, sgRNA, replicate well, and the FlowJo export and well it came from |

## Calculation

1. For each replicate well: log2(%GFP⁺ on day n / %GFP⁺ of the same replicate on day 3, the baseline).
2. Subtract the mean of all control-sgRNA wells on that day.
3. Plot the mean ± SD across replicate wells for each sgRNA.

## Running

```
python C2BBe1_growth_screen.py
```

Writes the per-well and per-sgRNA values and the plot (PDF and PNG) to `output/`.

Requires Python 3 with pandas, numpy and matplotlib.
