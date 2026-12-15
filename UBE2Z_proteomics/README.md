# UBE2Z_proteomics

TMT proteomics of UBE2Z knockdown cells.

CRISPRi H1 hPSCs carrying a UBE2Z or non-targeting control sgRNA were collected as hPSCs and after 24 h of primitive streak differentiation (n = 3 per condition). Samples were labelled with TMTpro and quantified in one multiplex. The raw data and search results are at ProteomeXchange/PRIDE (PXD085430).

This folder tests whether UBE2Z knockdown changes the abundance of the cytoplasmic tails of E-CADHERIN (CDH1) and P-CADHERIN (CDH3) separately from the rest of each protein.

| File | Description |
|---|---|
| `UBE2Z_proteomics.py` | Runs the analysis below. |
| `data_TMT_peptides/CDH1_CDH3_peptide_log2_intensity.csv` | One row per CDH1 or CDH3 peptide: UniProt entry, sequence (`M*`, oxidized methionine), first and last residue, and log2 TMT reporter intensity in each sample. Intensities are summed over the peptide-spectrum matches for each peptide and normalized per TMT channel. Columns are `<cell state>_<control or UBE2Z_KD>_<replicate>`, with cell state `hPSC` or `PS_24h` (primitive streak, 24 h). |
| `data_TMT_peptides/CDH1_CDH3_domains_UniProt.csv` | Domain boundaries from UniProt (P12830, P22223): signal peptide and propeptide, cadherin repeats EC1–EC5, transmembrane segment and cytoplasmic tail. |

## Analysis

| Analysis (output name) | Content | Statistics |
|---|---|---|
| `cadherin_domain_abundance_CDH1`, `cadherin_domain_abundance_CDH3` | log2 fold change (UBE2Z knockdown vs control) in each cell state for the cytoplasmic tail and for the rest of the protein, drawn to scale on the domain structure. Regions with p < 0.01 are outlined (**). The table `cadherin_domain_abundance.csv` lists peptide counts, mean log2 intensities, fold changes, standard errors and p-values. | Peptide intensities summed within each region per sample, log2-transformed; two-sided Welch's t-test (n = 3 vs 3), unadjusted p-values |

Peptides starting at or after the first cytoplasmic residue (CDH1 731, CDH3 678) are assigned to the cytoplasmic tail. All other peptides are assigned to the rest of the protein.

## Running

```
python UBE2Z_proteomics.py
```

Writes a table, and a PDF and PNG for each protein, to `output/`.

Requires Python 3 with pandas, numpy, scipy and matplotlib.
