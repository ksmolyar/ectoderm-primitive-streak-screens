"""
Secondary CRISPRi screens with the 2,250-gene sublibrary, compared with the genome-wide
screens that nominated those genes.

The sublibrary screens repeated the genome-wide workflow (transduction, differentiation,
staining, FACS into marker-high and marker-low bins, sgRNA sequencing) with an sgRNA
sublibrary targeting the top-scoring genes. Samples: undifferentiated hPSCs, and ectoderm
and primitive streak at 12, 18 and 24 h, each in two independent differentiations.

Inputs
    data_gene_phenotypes/sublibrary_gene_phenotypes.csv
        Gene-level sublibrary phenotypes, one column per screen and replicate
        (<screen>_rep1, <screen>_rep2). Screens are hPSC, Ecto_12h/18h/24h and
        PS_12h/18h/24h. A gene's phenotype is the mean of its three sgRNAs with the
        largest absolute phenotype, as in the genome-wide screens. Empty cells are
        screens in which the gene had too few reads to be scored.
    ../supplementary_data/TableS1_Genomewide_screen_phenotypes.csv
        The matching genome-wide gene-level phenotypes.

Sign conventions follow the genome-wide screens: hPSC, log2(NANOG low/high); ectoderm,
log2(NANOG high/low); primitive streak, log2(BRACHYURY low/high). Positive values mark
genes required for that cell identity. Each screen's two replicates are averaged, keeping
genes scored in both.

Analyses (output/)
    correlation_sublibrary_vs_genome_wide   Pearson correlation of gene-level phenotypes
                                            between every sublibrary and genome-wide
                                            screen, over genes scored in both; rows and
                                            columns ordered by hierarchical clustering
                                            (average linkage, 1 - Pearson r)
    primitive_streak_18h_sublibrary_vs_genome_wide   gene-level phenotypes compared at 18 h
    ectoderm_18h_sublibrary_vs_genome_wide           the same for ectoderm
    sublibrary_vs_genome_wide_correlations.csv       n, Pearson r and p for the seven
                                                     matched screen pairs

Usage
    python sublibrary_screens.py

Requires: pandas, numpy, scipy, matplotlib, seaborn.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from scipy import stats

HERE = Path(__file__).resolve().parent
DATA = HERE / "data_gene_phenotypes" / "sublibrary_gene_phenotypes.csv"
TABLE_S1 = HERE.parent / "supplementary_data" / "TableS1_Genomewide_screen_phenotypes.csv"
OUT = HERE / "output"

# sublibrary screen -> (genome-wide column in table S1, label)
SCREENS = {
    "hPSC": ("hPSC_L2FC", "Pluripotency"),
    "Ecto_12h": ("Ecto_12h_L2FC", "Ectoderm 12 h"),
    "Ecto_18h": ("Ecto_18h_L2FC", "Ectoderm 18 h"),
    "Ecto_24h": ("Ecto_24h_L2FC", "Ectoderm 24 h"),
    "PS_12h": ("PS_12h_L2FC", "Primitive streak 12 h"),
    "PS_18h": ("PS_18h_L2FC", "Primitive streak 18 h"),
    "PS_24h": ("PS_24h_L2FC", "Primitive streak 24 h"),
}
# genes to label, with the label offset in points and its horizontal alignment
SCATTERS = {
    "PS_18h": dict(name="primitive_streak_18h", color="#C0604D",
                   axis=r"Log$_2$(BRACHYURY$^{low}$/BRACHYURY$^{high}$)",
                   genes={"CTNNB1": (6, 3, "left"), "FOXH1": (-6, 3, "right"),
                          "POU5F1": (6, -9, "left"), "NF2": (0, 7, "center"),
                          "DHX36": (7, 1, "left"), "SMAD4": (-7, 0, "right"),
                          "APC": (0, 7, "center"), "SOCS4": (7, 1, "left"),
                          "TM9SF2": (7, -2, "left")}),
    "Ecto_18h": dict(name="ectoderm_18h", color="#4A6FA5",
                     axis=r"Log$_2$(NANOG$^{high}$/NANOG$^{low}$)",
                     genes={"SMAD4": (7, 1, "left"), "DHX36": (-7, 2, "right"),
                            "NEDD8": (7, 0, "left"), "NAE1": (0, -10, "center"),
                            "NANOG": (-8, 7, "right"), "POU5F1": (-8, -4, "right"),
                            "PRDM14": (-7, -2, "right")}),
}

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42,
})


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def load():
    sub = pd.read_csv(DATA, index_col="gene")
    # average the two differentiations, keeping genes scored in both
    sublib = pd.DataFrame({
        s: sub[[f"{s}_rep1", f"{s}_rep2"]].mean(axis=1).where(
            sub[[f"{s}_rep1", f"{s}_rep2"]].notna().all(axis=1))
        for s in SCREENS})
    genome = pd.read_csv(TABLE_S1, index_col="gene")[[c for c, _ in SCREENS.values()]]
    genome.columns = list(SCREENS)
    return sublib, genome.reindex(sublib.index)


def correlations(sublib, genome):
    """Pearson r for every sublibrary x genome-wide screen pair."""
    mat = pd.DataFrame(index=list(SCREENS), columns=list(SCREENS), dtype=float)
    rows = []
    for s in SCREENS:
        for gw in SCREENS:
            x, y = sublib[s], genome[gw]
            k = x.notna() & y.notna()
            r, p = stats.pearsonr(x[k], y[k])
            mat.loc[s, gw] = r
            if s == gw:
                rows.append(dict(screen=SCREENS[s][1], n_genes=int(k.sum()),
                                 pearson_r=r, pearson_p=p))
    return mat, pd.DataFrame(rows)


def correlation_heatmap(mat):
    labels = [SCREENS[s][1] for s in mat.index]
    m = mat.copy()
    m.index, m.columns = labels, labels
    g = sns.clustermap(m, cmap="PuOr_r", vmin=-1, vmax=1, center=0, annot=True, fmt=".2f",
                       annot_kws={"size": 7}, linewidths=0, figsize=(5.6, 5.0),
                       method="average", metric="correlation",
                       dendrogram_ratio=(0.14, 0.14), cbar_pos=(1.0, 0.4, 0.03, 0.22),
                       cbar_kws={"label": "Pearson r", "ticks": [-1, 0, 1]})
    g.ax_heatmap.set_xlabel("Genome-wide screens", fontsize=10)
    g.ax_heatmap.set_ylabel("Sublibrary screens", fontsize=10)
    g.ax_heatmap.yaxis.set_label_position("right")
    plt.setp(g.ax_heatmap.get_xticklabels(), rotation=90, fontsize=8)
    plt.setp(g.ax_heatmap.get_yticklabels(), rotation=0, fontsize=8)
    for ext in ("pdf", "png"):
        g.savefig(OUT / f"correlation_sublibrary_vs_genome_wide.{ext}",
                  dpi=300, bbox_inches="tight")
    plt.close(g.fig)


def scatter(screen, sublib, genome):
    cfg = SCATTERS[screen]
    x, y = sublib[screen], genome[screen]
    k = x.notna() & y.notna()
    x, y = x[k], y[k]
    hl = [g for g in cfg["genes"] if g in x.index]

    fig, ax = plt.subplots(figsize=(3.2, 3.2))
    ax.axhline(0, color="black", lw=0.8, zorder=1)
    ax.axvline(0, color="black", lw=0.8, zorder=1)
    ax.scatter(x, y, s=7, c="#D9D9D9", linewidths=0, zorder=2, rasterized=True)
    ax.scatter(x[hl], y[hl], s=34, c=cfg["color"], edgecolors="white", linewidths=0.6,
               zorder=3)
    for g in hl:
        dx, dy, ha = cfg["genes"][g]
        ax.annotate(g, (x[g], y[g]), xytext=(dx, dy), textcoords="offset points",
                    fontsize=8, fontstyle="italic", ha=ha, zorder=4)
    ax.set_xlabel("Sublibrary\n" + cfg["axis"], fontsize=9)
    ax.set_ylabel("Genome-wide\n" + cfg["axis"], fontsize=9)
    ax.tick_params(labelsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    save(fig, f"{cfg['name']}_sublibrary_vs_genome_wide")


def main():
    OUT.mkdir(exist_ok=True)
    sublib, genome = load()
    mat, matched = correlations(sublib, genome)
    mat.to_csv(OUT / "correlation_sublibrary_vs_genome_wide.csv", float_format="%.4f")
    matched.to_csv(OUT / "sublibrary_vs_genome_wide_correlations.csv", index=False,
                   float_format="%.4g")
    correlation_heatmap(mat)
    for screen in SCATTERS:
        scatter(screen, sublib, genome)
    print(f"{len(sublib)} genes with a sublibrary phenotype in at least one screen")
    print(matched.to_string(index=False, float_format=lambda v: f"{v:.4g}"))


if __name__ == "__main__":
    main()
