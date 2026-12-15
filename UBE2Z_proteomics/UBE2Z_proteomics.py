"""
Domain-resolved E-CADHERIN (CDH1) and P-CADHERIN (CDH3) abundance in UBE2Z CRISPRi
knockdown cells, from TMT total proteome mass spectrometry of hPSCs and of cells at 24 h
of primitive streak differentiation (n = 3 per condition).

Inputs (data_TMT_peptides/)
    CDH1_CDH3_peptide_log2_intensity.csv   one row per CDH1 or CDH3 peptide: UniProt entry,
                                           sequence (M* = oxidized methionine), residue start
                                           and end, and channel-normalized log2 TMT intensity
                                           for each sample (<cell state>_<control|UBE2Z_KD>_<rep>)
    CDH1_CDH3_domains_UniProt.csv          domain boundaries (UniProt P12830, P22223)

Calculation
    Each peptide is assigned to the cytoplasmic tail (start >= first cytoplasmic residue) or
    to the rest of the protein (signal peptide, propeptide, cadherin repeats and transmembrane
    segment). For each sample, peptide intensities within a region are summed on the linear
    scale and log2-transformed. Knockdown and control are compared by a two-sided Welch's
    t-test (n = 3 vs 3); p-values are not adjusted. Regions with p < 0.01 are outlined.

Outputs (output/)
    cadherin_domain_abundance_CDH1   E-CADHERIN panel
    cadherin_domain_abundance_CDH3   P-CADHERIN panel
    cadherin_domain_abundance.csv    per region: peptides, mean log2 intensity, log2 fold
                                     change, SE and p-value

Usage
    python UBE2Z_proteomics.py

Requires: pandas, numpy, scipy, matplotlib.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from scipy import stats

HERE = Path(__file__).resolve().parent
DATA = HERE / "data_TMT_peptides"
OUT = HERE / "output"

GENES = {"CDH1": "E-CADHERIN", "CDH3": "P-CADHERIN"}
STATES = {"hPSC": "hPSC", "PS_24h": "Primitive\nstreak 24 h"}
REGIONS = {"REST": "Ectodomain (extracellular)", "ICD": "cytoplasmic\ntail"}
P_CUTOFF = 0.01
VLIM = 0.9
CMAP = plt.get_cmap("RdBu_r")
GREY, TAIL, MUTED = "#EBEBEB", "#6B503C", "#808080"

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.bf": "Arial:italic",
})


def region_stats(pep, domains):
    rows = []
    for gene in GENES:
        p = pep[pep["gene"] == gene]
        icd_start = domains.loc[(gene, "ICD"), "start"]
        region = np.where(p["start"] >= icd_start, "ICD", "REST")
        for state in STATES:
            for reg in REGIONS:
                q = p[region == reg]
                ctrl = np.log2((2 ** q[[f"{state}_control_{r}" for r in (1, 2, 3)]]).sum())
                kd = np.log2((2 ** q[[f"{state}_UBE2Z_KD_{r}" for r in (1, 2, 3)]]).sum())
                rows.append(dict(
                    gene=gene, region=reg, cell_state=state, n_peptides=len(q),
                    mean_log2_control=ctrl.mean(), mean_log2_UBE2Z_KD=kd.mean(),
                    log2FC_UBE2Z_KD_vs_control=kd.mean() - ctrl.mean(),
                    SE_log2FC=np.sqrt(ctrl.var(ddof=1) / 3 + kd.var(ddof=1) / 3),
                    p_value_two_sided_Welch_t_test=stats.ttest_ind(
                        kd, ctrl, equal_var=False).pvalue))
    return pd.DataFrame(rows)


def panel(gene, table, domains):
    d = domains.loc[gene]
    length, icd = d.loc["ICD", "end"], d.loc["ICD", "start"]
    spans = {"REST": (0, icd - 1), "ICD": (icd - 1, length)}
    norm = mpl.colors.Normalize(-VLIM, VLIM)
    h = 0.74

    fig, ax = plt.subplots(figsize=(5.2, 2.6))
    # domain row
    y = 3.4
    for reg, (a, b) in spans.items():
        ax.add_patch(Rectangle((a, y - h / 2), b - a, h, color=GREY if reg == "REST" else TAIL))
        ax.text((a + b) / 2, y, REGIONS[reg], ha="center", va="center",
                fontsize=8 if reg == "REST" else 6.5, color="black" if reg == "REST" else "white")
    ax.text(-0.015 * length, y, "Domain", ha="right", va="center", fontsize=9)
    # domain architecture and residue axis
    ya = y - h / 2 - 0.18
    for (a, b), label in [((d.loc["sig/pro", "start"], d.loc["sig/pro", "end"]), "Signal/\npropeptide"),
                          ((d.loc["EC1", "start"], d.loc["EC5", "end"]), "Cadherin repeats"),
                          ((d.loc["TM", "start"], d.loc["TM", "end"]), "TM"),
                          ((icd, length), "β-catenin\nbinding\ndomain")]:
        ax.plot([a, b], [ya, ya], color=MUTED, lw=0.6)
        ax.text((a + b) / 2, ya - 0.08, label, ha="center", va="top", fontsize=5.5,
                color="#C0392B" if label.startswith("β") else MUTED, linespacing=1.0)
    ax.text(-0.015 * length, ya - 0.55, "Residue\nposition", ha="right", va="center", fontsize=8)
    yt = ya - 0.75
    for t in range(0, length, 200):
        ax.text(t, yt, str(t), ha="center", va="center", fontsize=7)
    # one row per cell state
    for i, (state, label) in enumerate(STATES.items()):
        y = 1.0 - i * 0.95
        for reg, (a, b) in spans.items():
            r = table[(table.gene == gene) & (table.region == reg) & (table.cell_state == state)].iloc[0]
            v, p = r["log2FC_UBE2Z_KD_vs_control"], r["p_value_two_sided_Welch_t_test"]
            sig = p < P_CUTOFF
            ax.add_patch(Rectangle((a, y - h / 2), b - a, h, facecolor=CMAP(norm(v)),
                                   edgecolor="black" if sig else "none", lw=1.6 if sig else 0,
                                   zorder=3 if sig else 2))
            ax.text((a + b) / 2, y, f"{v:+.2f}" + ("**" if sig else ""), ha="center", va="center",
                    fontsize=9, color="white" if abs(v) > 0.55 else "black", zorder=4)
        ax.text(-0.015 * length, y, label, ha="right", va="center", fontsize=9)
    ax.set_xlim(0, length)
    ax.set_ylim(-0.4, 3.85)
    ax.axis("off")
    ax.set_title(GENES[gene], fontsize=10)
    cax = fig.add_axes([0.93, 0.25, 0.02, 0.3])
    cb = fig.colorbar(mpl.cm.ScalarMappable(norm, CMAP), cax=cax, ticks=[-0.5, 0, 0.5])
    cb.outline.set_visible(False)
    cb.ax.tick_params(labelsize=7, length=0)
    cb.set_label(r"Log$_2$($\mathbf{UBE2Z}$ KD/control)", fontsize=7)
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"cadherin_domain_abundance_{gene}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    OUT.mkdir(exist_ok=True)
    pep = pd.read_csv(DATA / "CDH1_CDH3_peptide_log2_intensity.csv")
    domains = pd.read_csv(DATA / "CDH1_CDH3_domains_UniProt.csv").set_index(["gene", "domain"])
    table = region_stats(pep, domains)
    table.to_csv(OUT / "cadherin_domain_abundance.csv", index=False, float_format="%.4g")
    for gene in GENES:
        panel(gene, table, domains)
    print(table.round(4).to_string(index=False))


if __name__ == "__main__":
    main()
