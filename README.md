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
| [`SMAD4_co-IP_mass_spec/`](SMAD4_co-IP_mass_spec/) | GFP-SMAD4 co-IP mass spectrometry (SKI/SKIL interactions). |
| [`WT_differentiation_timecourse/`](WT_differentiation_timecourse/) | Single-cell CellPlex time course of unperturbed hPSC differentiation. |
| [`supplementary_data/`](supplementary_data/) | Supplementary tables and sgRNA library tables. |

## Figure guide

| Figure panel | Code | Output |
|---|---|---|
| Fig. 3H-I, fig. S4G-H | [`western_blot_quantification/`](western_blot_quantification/) | `NANOG_quantification`, `SPOP_quantification` |
| Fig. 4I | [`SMAD4_co-IP_mass_spec/`](SMAD4_co-IP_mass_spec/) | `SMAD4_interactors_ectoderm` |
| fig. S5J | [`SMAD4_co-IP_mass_spec/`](SMAD4_co-IP_mass_spec/) | `SKI_SKIL_abundance_by_cell_state` |
| Fig. 5G | [`depmap/`](depmap/) | `UBE2Z_gene_effect_distribution` |
| Fig. 5H | [`depmap/`](depmap/) | `UBE2Z_codependencies` |
| Fig. 5I | [`depmap/`](depmap/) | `WNT_target_expression_all_lines` |
| fig. S7A | [`depmap/`](depmap/) | `UBE2Z_vs_CTNNB1_all_lines` |
| fig. S7B | [`depmap/`](depmap/) | `lineage_composition` |
| fig. S7C | [`depmap/`](depmap/) | `UBE2Z_vs_CTNNB1_by_lineage` |
| fig. S7D | [`depmap/`](depmap/) | `WNT_target_expression_non_colorectal` |
| Fig. 6C | [`suppressor_screen/`](suppressor_screen/) | `ranked_gene_phenotypes` |
| fig. S8B | [`suppressor_screen/`](suppressor_screen/) | `sgRNA_phenotypes_selected_genes` |
| Table S3 | [`suppressor_screen/`](suppressor_screen/) | `gene_phenotypes.csv` |

## Data availability

_[GEO / PRIDE accessions — to be added]_

## Software

_[Python and package versions — to be added]_
