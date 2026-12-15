# ectoderm-primitive-streak-screens

Analysis code accompanying the paper: _[title, authors, journal, year — to be added]_.

## Repository layout

| Folder | Contents |
|---|---|
| [`genome_scale_screens/`](genome_scale_screens/) | Genome-wide CRISPRi screens in hPSCs, primitive streak and ectoderm. |
| [`sublibrary_screens/`](sublibrary_screens/) | Secondary CRISPRi screens with the 2,250-gene sublibrary. |
| [`perturb-seq/`](perturb-seq/) | Perturb-seq of hPSC, primitive streak and ectoderm knockdowns. |
| [`suppressor_screen/`](suppressor_screen/) | TBXT suppressor screen in UBE2Z knockout cells. |
| [`UBE2Z_proteomics/`](UBE2Z_proteomics/) | TMT proteomics of UBE2Z knockdown cells. |
| [`bulk_RNA-seq/`](bulk_RNA-seq/) | Bulk RNA-seq of CRISPRi knockdowns in C2BBe1 cells and differentiating hPSCs. |
| [`western_blot_quantification/`](western_blot_quantification/) | Western blot quantification of SPOP and NANOG after SPOP knockdown. |
| [`depmap/`](depmap/) | DepMap analysis of UBE2Z dependency in cancer cell lines. |
| [`C2BBe1_growth_screen/`](C2BBe1_growth_screen/) | Arrayed CRISPRi growth assay in C2BBe1 colorectal carcinoma cells. |
| [`SMAD4_co-IP_mass_spec/`](SMAD4_co-IP_mass_spec/) | GFP-SMAD4 co-IP mass spectrometry (SKI/SKIL interactions). |
| [`WT_differentiation_timecourse/`](WT_differentiation_timecourse/) | Single-cell CellPlex time course of unperturbed hPSC differentiation. |
| [`supplementary_data/`](supplementary_data/) | Supplementary tables and sgRNA library tables. |

## Figure guide

| Figure panel | Code | Output |
|---|---|---|
| Fig. 3H-I, fig. S4G-H | [`western_blot_quantification/`](western_blot_quantification/) | `NANOG_quantification`, `SPOP_quantification` |
| Fig. 4I | [`SMAD4_co-IP_mass_spec/`](SMAD4_co-IP_mass_spec/) | `SMAD4_interactors_ectoderm` |
| Fig. 5G | [`depmap/`](depmap/) | `UBE2Z_gene_effect_distribution` |
| Fig. 5H | [`depmap/`](depmap/) | `UBE2Z_codependencies` |
| Fig. 5I | [`depmap/`](depmap/) | `WNT_target_expression_all_lines` |
| Fig. 5K | [`bulk_RNA-seq/C2BBe1/`](bulk_RNA-seq/C2BBe1/) | `volcano_UBE2Z_KD_day9_WNT` |
| Fig. 5L | [`bulk_RNA-seq/C2BBe1/`](bulk_RNA-seq/C2BBe1/) | `WNT_target_heatmap_day11` |
| Fig. 5M | [`bulk_RNA-seq/C2BBe1/`](bulk_RNA-seq/C2BBe1/) | `volcano_UBE2Z_KD_day9_markers` |
| Fig. 5N | [`bulk_RNA-seq/C2BBe1/`](bulk_RNA-seq/C2BBe1/) | `UBE2Z_vs_CTNNB1_KD_day5` |
| Fig. 6A | [`bulk_RNA-seq/hPSC_differentiation/`](bulk_RNA-seq/hPSC_differentiation/) | `WNT_targets_UBR_knockdown_heatmap` |
| Fig. 6C | [`suppressor_screen/`](suppressor_screen/) | `ranked_gene_phenotypes` |
| Fig. 6D | [`bulk_RNA-seq/hPSC_differentiation/`](bulk_RNA-seq/hPSC_differentiation/) | `WNT_targets_UBE2Z-KO_cadherin_KD` |
| Fig. 6E | [`UBE2Z_proteomics/`](UBE2Z_proteomics/) | `cadherin_domain_abundance_CDH1` |
| fig. S1A | [`bulk_RNA-seq/hPSC_differentiation/`](bulk_RNA-seq/hPSC_differentiation/) | `PCA_WT_vs_CRISPRi` |
| fig. S1B | [`bulk_RNA-seq/hPSC_differentiation/`](bulk_RNA-seq/hPSC_differentiation/) | `marker_heatmap_WT_vs_CRISPRi` |
| fig. S2D | [`sublibrary_screens/`](sublibrary_screens/) | `correlation_sublibrary_vs_genome_wide` |
| fig. S2E | [`sublibrary_screens/`](sublibrary_screens/) | `primitive_streak_18h_sublibrary_vs_genome_wide` |
| fig. S2F | [`sublibrary_screens/`](sublibrary_screens/) | `ectoderm_18h_sublibrary_vs_genome_wide` |
| fig. S3M | [`WT_differentiation_timecourse/`](WT_differentiation_timecourse/) | `UMAP_timecourse` |
| fig. S3N | [`WT_differentiation_timecourse/`](WT_differentiation_timecourse/) | `GEP_usage_timecourse` |
| fig. S5G | [`WT_differentiation_timecourse/`](WT_differentiation_timecourse/) | `hPSC_expression_TGFb_targets` |
| fig. S5H | [`WT_differentiation_timecourse/`](WT_differentiation_timecourse/) | `pseudobulk_ectoderm_TGFb_targets` |
| fig. S5J | [`SMAD4_co-IP_mass_spec/`](SMAD4_co-IP_mass_spec/) | `SKI_SKIL_abundance_by_cell_state` |
| fig. S6D | [`WT_differentiation_timecourse/`](WT_differentiation_timecourse/) | `hPSC_expression_UBE2Z_cascade` |
| fig. S6E | [`WT_differentiation_timecourse/`](WT_differentiation_timecourse/) | `pseudobulk_streak_UBE2Z_cascade` |
| fig. S7A | [`depmap/`](depmap/) | `UBE2Z_vs_CTNNB1_all_lines` |
| fig. S7B | [`depmap/`](depmap/) | `lineage_composition` |
| fig. S7C | [`depmap/`](depmap/) | `UBE2Z_vs_CTNNB1_by_lineage` |
| fig. S7D | [`depmap/`](depmap/) | `WNT_target_expression_non_colorectal` |
| fig. S7E | [`bulk_RNA-seq/C2BBe1/`](bulk_RNA-seq/C2BBe1/) | `knockdown_CPM_day5` |
| fig. S7F | [`C2BBe1_growth_screen/`](C2BBe1_growth_screen/) | `growth_relative_sgRNA_abundance` |
| fig. S7G | [`bulk_RNA-seq/C2BBe1/`](bulk_RNA-seq/C2BBe1/) | `volcano_CTNNB1_KD_day5_WNT` |
| fig. S7H | [`bulk_RNA-seq/C2BBe1/`](bulk_RNA-seq/C2BBe1/) | `volcano_UBA6_KD_day16_WNT` |
| fig. S7I | [`bulk_RNA-seq/C2BBe1/`](bulk_RNA-seq/C2BBe1/) | `GSEA_Hallmark_UBE2Z_KD_day9` |
| fig. S7J | [`bulk_RNA-seq/C2BBe1/`](bulk_RNA-seq/C2BBe1/) | `marker_heatmap_day5`, `marker_heatmap_day11` |
| fig. S8A | [`bulk_RNA-seq/hPSC_differentiation/`](bulk_RNA-seq/hPSC_differentiation/) | `knockdown_UBE2Z_UBR` |
| fig. S8B | [`suppressor_screen/`](suppressor_screen/) | `sgRNA_phenotypes_selected_genes` |
| fig. S8C | [`bulk_RNA-seq/hPSC_differentiation/`](bulk_RNA-seq/hPSC_differentiation/) | `cadherin_knockdown_UBE2Z-WT` |
| fig. S8D | [`bulk_RNA-seq/hPSC_differentiation/`](bulk_RNA-seq/hPSC_differentiation/) | `WNT_targets_UBE2Z-WT_cadherin_KD` |
| fig. S8E | [`UBE2Z_proteomics/`](UBE2Z_proteomics/) | `cadherin_domain_abundance_CDH3` |
| Table S3 | [`suppressor_screen/`](suppressor_screen/) | `gene_phenotypes.csv` |
| Table S4 (C2BBe1 set) | [`bulk_RNA-seq/C2BBe1/`](bulk_RNA-seq/C2BBe1/) | `C2BBe1_WNT_target_set.csv` |

## Data availability

_[GEO / PRIDE accessions — to be added]_

## Software

_[Python and package versions — to be added]_
