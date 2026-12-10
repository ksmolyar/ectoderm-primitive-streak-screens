"""
UBE2Z-/- suppressor screen: genome-wide CRISPRi screen for knockdowns that rescue
BRACHYURY expression in UBE2Z-/- cells differentiated to primitive streak.

UBE2Z-/- CRISPRi H1 hPSCs carrying the genome-wide hCRISPRi-v2 (top 5) library were
mixed with UBE2Z+/+ CRISPRi hPSCs carrying 44 barcoded non-targeting sgRNAs,
differentiated to primitive streak for 24 h, and sorted on BRACHYURY into the top
and bottom 15%.

Input (data_sgRNA_counts/)
    BRACHYURY_sort_sgRNA_counts.csv
        sgRNA read counts in the BRACHYURY-low and BRACHYURY-high sorted populations.
        gene = target gene; "negative_control" = non-targeting sgRNAs in UBE2Z-/- cells;
        "UBE2Z+/+_control" = barcoded non-targeting sgRNAs in UBE2Z+/+ cells.
        sgRNAs with no reads in either population are omitted.

Scoring
    1. Add a pseudocount of 1 to every count.
    2. sgRNA phenotype = log2(BRACHYURY high / low). sgRNAs are kept if
       high + low >= 50 and each population has >= 2 counts.
    3. Subtract the mean phenotype of the non-targeting sgRNAs (UBE2Z-/- cells).
    4. Gene phenotype = mean of the 3 sgRNAs with the largest absolute phenotype;
       genes with >= 3 sgRNAs passing the filter.
    5. p-value = two-sided Mann-Whitney U test, those 3 sgRNAs vs all non-targeting
       sgRNAs (UBE2Z-/- cells).
    Positive values: knockdown increases BRACHYURY expression (rescue).

Outputs (output/)
    gene_phenotypes.csv                 gene phenotype, Mann-Whitney p, number of sgRNAs
    sgRNA_phenotypes.csv                every sgRNA phenotype
    ranked_gene_phenotypes.pdf / .png   genes ranked by phenotype, cadherins highlighted,
                                        with a zoom on the positive tail
    sgRNA_phenotypes_selected_genes.pdf / .png
                                        sgRNA phenotypes for controls and selected genes;
                                        dotted lines, mean +/- 2 SD of non-targeting sgRNAs

Usage
    python suppressor_screen.py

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
from matplotlib.patches import Rectangle
from scipy.stats import mannwhitneyu

HERE = Path(__file__).resolve().parent
DATA = HERE / "data_sgRNA_counts" / "BRACHYURY_sort_sgRNA_counts.csv"
OUT = HERE / "output"

MIN_SUM, MIN_EACH = 50, 2
NT, WT = "negative_control", "UBE2Z+/+_control"
CADHERINS = {"CDH1": "E-CADHERIN", "CDH3": "P-CADHERIN", "CDH2": "N-CADHERIN"}
STRIP_GENES = [WT, NT, "T", "UBE2Z", "UBA6", "UBR1", "CAPN15"]
RED = "#941C1F"
GREY = "#cccccc"

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
})


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Scoring
# ---------------------------------------------------------------------------

def sgrna_phenotypes():
    df = pd.read_csv(DATA, index_col="sgRNA")
    low, high = df["BRACHYURY_low"] + 1, df["BRACHYURY_high"] + 1
    passes = (low + high >= MIN_SUM) & (low >= MIN_EACH) & (high >= MIN_EACH)
    df["log2_high_over_low"] = np.log2(high / low).where(passes)
    nt_mean = df.loc[df["gene"] == NT, "log2_high_over_low"].mean()
    df["phenotype"] = df["log2_high_over_low"] - nt_mean
    return df


def gene_phenotypes(sg):
    nt = sg.loc[sg["gene"] == NT, "phenotype"].dropna().to_numpy()
    targeting = sg[~sg["gene"].isin([NT, WT])].dropna(subset=["phenotype"]).copy()
    targeting["abs"] = targeting["phenotype"].abs()
    n_sgrnas = targeting.groupby("gene").size()
    top3 = (targeting.sort_values("abs", ascending=False, kind="stable")
            .groupby("gene").head(3))
    top3 = top3[top3["gene"].isin(n_sgrnas[n_sgrnas >= 3].index)]

    genes = top3.groupby("gene")["phenotype"].agg(phenotype="mean")
    genes["MW_p_value"] = top3.groupby("gene")["phenotype"].apply(
        lambda x: mannwhitneyu(x, nt, alternative="two-sided").pvalue)
    genes["neg_log10_MW_p_value"] = -np.log10(genes["MW_p_value"])
    genes["n_sgRNAs_measured"] = n_sgrnas.reindex(genes.index)
    return genes.sort_values("phenotype", ascending=False)


# ---------------------------------------------------------------------------
# Plots
# ---------------------------------------------------------------------------

def ranked_gene_phenotypes(genes):
    df = genes[["phenotype"]].sort_values("phenotype").reset_index()
    df["rank"] = np.arange(1, len(df) + 1)
    hl = df["gene"].isin(CADHERINS)
    zoom = df[df["phenotype"] > 0]

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(6, 3))
    ax1.scatter(df.loc[~hl, "rank"], df.loc[~hl, "phenotype"], c=GREY, s=6, linewidths=0,
                zorder=3, rasterized=True)
    ax1.scatter(df.loc[hl, "rank"], df.loc[hl, "phenotype"], c=RED, s=20, linewidths=0, zorder=4)
    z_hl = zoom["gene"].isin(CADHERINS)
    ax2.scatter(zoom.loc[~z_hl, "rank"], zoom.loc[~z_hl, "phenotype"], c=GREY, s=25,
                linewidths=0, zorder=3, rasterized=True)
    ax2.scatter(zoom.loc[z_hl, "rank"], zoom.loc[z_hl, "phenotype"], c=RED, s=60,
                edgecolors="white", linewidths=0.3, zorder=4)
    for _, row in zoom[z_hl].iterrows():
        ax2.annotate(CADHERINS[row["gene"]], (row["rank"], row["phenotype"]),
                     xytext=(-8, 0), textcoords="offset points", ha="right", va="center",
                     color=RED, fontsize=11, fontstyle="italic")

    for ax in (ax1, ax2):
        ax.axhline(0, color="#aaaaaa", lw=0.8, zorder=2)
        ax.set_xlabel("Rank", fontsize=11)
        ax.spines[["top", "right"]].set_visible(False)
    ax1.set_ylabel(r"Log$_2$(BRACHYURY high/low)", fontsize=10)
    ax1.set_xlim(right=df["rank"].max() + 650)
    ymin, ymax = ax1.get_ylim()
    x0 = zoom["rank"].min()
    ax1.add_patch(Rectangle((x0, ymin), df["rank"].max() + 500 - x0, ymax - ymin,
                            facecolor="#185FA5", alpha=0.04, edgecolor="#185FA5",
                            linestyle="dotted", linewidth=0.8, zorder=0))
    ax1.set_ylim(ymin, ymax)
    fig.suptitle(r"$\it{UBE2Z}$$-$/$-$ suppressor screen", fontsize=11)
    fig.tight_layout()
    save(fig, "ranked_gene_phenotypes")


def sgrna_phenotypes_selected_genes(sg, n_shown=5, seed=6):
    """Groups with more than 10 sgRNAs (the control groups) are shown as a random
    sample of n_shown sgRNAs."""
    sub = sg[sg["gene"].isin(STRIP_GENES)].dropna(subset=["phenotype"])
    shown = pd.concat([g if len(g) < 11 else g.sample(n=n_shown, random_state=seed)
                       for _, g in sub.groupby("gene")])
    labels = {WT: "Control (+/+)", NT: "Control (−/−)", "T": "TBXT"}
    shown = shown.assign(label=shown["gene"].map(lambda g: labels.get(g, g)))
    order = [labels.get(g, g) for g in STRIP_GENES]

    nt = sg.loc[sg["gene"] == NT, "phenotype"]
    fig, ax = plt.subplots(figsize=(4.4, 3.25))
    sns.stripplot(data=shown, x="label", y="phenotype", order=order, hue="label",
                  palette={l: ("#999999" if l == labels[WT] else "#A93323") for l in order},
                  size=9, edgecolor="black", linewidth=1, jitter=0.1, legend=False, ax=ax)
    for k in (-2, 2):
        ax.axhline(nt.mean() + k * nt.std(), color="#C04040", linestyle="dotted", alpha=0.5)
    ax.axhline(0, color="black", lw=1)
    ax.set_xlabel("")
    ax.set_ylabel("Log$_2$(BRACHYURY\nhigh/low)", fontsize=11)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, rotation=90, fontsize=11)
    for tick in ax.get_xticklabels():
        tick.set_fontstyle("normal" if tick.get_text().startswith("Control") else "italic")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    save(fig, "sgRNA_phenotypes_selected_genes")


def main():
    OUT.mkdir(exist_ok=True)
    sg = sgrna_phenotypes()
    genes = gene_phenotypes(sg)
    sg.drop(columns=["log2_high_over_low"]).to_csv(OUT / "sgRNA_phenotypes.csv")
    genes.to_csv(OUT / "gene_phenotypes.csv", float_format="%.6g")
    ranked_gene_phenotypes(genes)
    sgrna_phenotypes_selected_genes(sg)

    n_nt = sg.loc[sg["gene"] == NT, "phenotype"].notna().sum()
    print(f"{len(genes)} genes scored; {n_nt} non-targeting sgRNAs")
    print("Top 10:", ", ".join(genes.index[:10]))
    rank = genes["phenotype"].rank(ascending=False).astype(int)
    print(genes.loc[list(CADHERINS)].assign(rank=rank).round(4).to_string())


if __name__ == "__main__":
    main()
