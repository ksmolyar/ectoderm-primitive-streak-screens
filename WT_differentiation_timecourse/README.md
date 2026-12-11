# WT_differentiation_timecourse

Single-cell CellPlex time course of unperturbed hPSC differentiation.

Wild-type H1 hPSCs, and cells at 6, 12, 18 and 24 h of primitive streak or ectoderm differentiation, were each labelled with one 10x Genomics Cell Multiplexing Oligo, pooled, and run in two lanes (Chromium Next GEM Single Cell 3′ v3.1). Reads were processed with Cell Ranger multi v9.0.1 against GRCh38-2024-A, and cells were assigned to samples by their oligo.

| File | Description |
|---|---|
| `WT_differentiation_timecourse.py` | Filtering, UMAP, gene expression program projection, expression in hPSCs, and pseudobulk time courses |

## Data

The 18 per-sample Cell Ranger outputs (`sample_filtered_feature_bc_matrix_<sample>_<lane>.h5`) are in GEO. Download them into one folder and pass it with `--h5-dir`. The gene expression program spectra (`--gep-spectra`) are table S2, from the Perturb-seq analysis.

## Processing

1. Combine the 18 samples (8,119 cells) and remove cells with fewer than 8,000 UMIs (464 cells).
2. Normalize to 10,000 counts per cell and log-transform.
3. Remove cells in the lowest 1% of GAPDH expression, leaving 7,578 cells.
4. UMAP: 3,000 highly variable genes, scaled; neighbors k = 50 on 40 principal components; min_dist 0.8, spread 1.2.
5. Gene expression programs: each cell's usage of the table S2 programs is estimated with starCAT against linear-scale normalized expression of all genes, with negative spectra values set to 0 and usages summing to 1 per cell.
6. Pseudobulk: for each sample, (UMIs for the gene + 0.5) / (all UMIs) × 10,000, as log2 fold change vs hPSC. The 95% interval comes from 1,000 bootstrap resamplings of cells.

## Outputs

| Output | Content |
|---|---|
| `cell_counts` | Cells per sample after each filter |
| `UMAP_timecourse` | UMAP coloured by sample |
| `GEP_usage_timecourse` | Usage of the five lineage programs in each sample; white point, median; dashed line, hPSC median |
| `hPSC_expression_TGFb_targets` | SKIL, NANOG, PMEPA1 and BAMBI in hPSCs, log2(CP10k + 1) |
| `hPSC_expression_UBE2Z_cascade` | UBA6, UBE2Z, UBR1–3, CAPN15 and UBD in hPSCs, log2(CP10k + 1) |
| `pseudobulk_ectoderm_TGFb_targets` | PMEPA1, BAMBI, SKIL and NANOG during ectoderm induction |
| `pseudobulk_streak_UBE2Z_cascade` | UBA6, UBE2Z, UBR1–3 and CAPN15 during primitive streak induction, with TBXT, MIXL1 and SOX2 for reference. Genes with no reads at any time point (UBD) are reported as not detected. |

## Running

```
python WT_differentiation_timecourse.py --h5-dir <folder of GEO .h5 files> \
    --gep-spectra <table S2 gene spectra .csv>
```

Writes plots (PDF and PNG) and tables to `output/`.

Requires Python 3 with scanpy, anndata, numpy, pandas, scipy, matplotlib, seaborn and starcatpy.
