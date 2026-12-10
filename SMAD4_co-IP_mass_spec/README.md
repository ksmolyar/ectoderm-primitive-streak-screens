# SMAD4_co-IP_mass_spec

GFP-SMAD4 co-IP mass spectrometry (SKI/SKIL interactions).

Endogenously GFP-tagged SMAD4 was pulled down with a GFP nanobody from RUES2 GFP-SMAD4 knock-in cells as hPSCs, ectoderm (24 h) and primitive streak (24 h), and from GFP-only control cells in ectoderm (24 h). Each condition has n = 3 biological replicates. All 12 eluates were labelled with TMTpro and quantified in one multiplex.

| File | Description |
|---|---|
| `SMAD4_co-IP_mass_spec.py` | Runs both analyses below. |
| `data_TMT_relative_abundance/GFP-SMAD4_pulldown_with_GFP_control.csv` | Protein relative abundance (%) across all 12 channels, including the GFP-only controls. Channels are not normalized to each other, which preserves enrichment over the control. |
| `data_TMT_relative_abundance/GFP-SMAD4_pulldown_by_cell_state.csv` | Protein relative abundance (%) across the 9 GFP-SMAD4 channels, with channel normalization. |

In both tables, each protein's values sum to 100 across the channels. The columns are `P_1-3` (hPSC), `Ecto_1-3` (ectoderm), `MPS_1-3` (primitive streak) and `Ecto_con_1-3` (GFP-only control, ectoderm).

## Analysis

| Analysis (output name) | Content | Statistics |
|---|---|---|
| `SMAD4_interactors_ectoderm` | GFP-SMAD4 vs GFP-only in ectoderm: log2 fold change against −log10(p) for every protein, with SMAD4, SKI and SKIL highlighted. The table lists all proteins. | Two-sided Welch's t-test on log2 relative abundance (n = 3 vs 3), unadjusted p-values |
| `SKI_SKIL_abundance_by_cell_state` | Mean relative abundance (%) of SKI and SKIL in GFP-SMAD4 pulldowns from hPSCs, ectoderm and primitive streak | — |

## Running

```
python SMAD4_co-IP_mass_spec.py
```

Writes a table, PDF and PNG for each analysis to `output/`. The input tables contain abundances only; the p-values are calculated by the script (column `p_value_two_sided_Welch_t_test_log2`).

Requires Python 3 with pandas, numpy, scipy, matplotlib and seaborn.
