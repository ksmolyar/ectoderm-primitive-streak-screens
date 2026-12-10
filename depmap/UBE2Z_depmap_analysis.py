"""
UBE2Z dependency in cancer cell lines (DepMap Public 26Q3+Score).

Analyses (one function each; output files share the analysis name)
--------
    gene_effect_distribution             UBE2Z gene effect across lines; dependent = gene effect < -0.75
    codependencies                       UBE2Z codependencies (positive correlation, q < 0.1), ranked
    WNT_target_expression_all_lines      AXIN2, SP5, LGR5 expression, UBE2Z-dependent vs remaining lines
    UBE2Z_vs_CTNNB1_all_lines            UBE2Z vs CTNNB1 gene effect, all lines
    lineage_composition                  lineages of UBE2Z-dependent vs remaining lines (lineages with
                                         >= 2 dependent lines); Bowel enrichment by Fisher's exact test
    UBE2Z_vs_CTNNB1_by_lineage           UBE2Z vs CTNNB1 gene effect, colorectal vs non-colorectal lines
    WNT_target_expression_non_colorectal as WNT_target_expression_all_lines, non-colorectal lines only

Inputs (data_downloaded_from_depmap/, downloaded from depmap.org, DepMap Public 26Q3+Score)
    UBE2Z_gene_effect_26Q3.csv             UBE2Z gene effect (CRISPR, Chronos), OncoTree lineage
    UBE2Z_codependencies_26Q3.csv          UBE2Z associations (Gene/Compound, Dataset, Correlation, Log10 q-value)
    UBE2Z_vs_CTNNB1_gene_effect_26Q3.csv   CTNNB1 and UBE2Z gene effect (CRISPR, Chronos), OncoTree lineage
    Wnt_target_expression_26Q3.csv         LGR5, AXIN2, SP5 expression, log2(TPM+1)

Statistics
    Pearson correlation (UBE2Z vs CTNNB1); two-sided Mann-Whitney U test (WNT target
    expression); two-sided Fisher's exact test (lineage composition).

Outputs (output/)
    one PDF and PNG per analysis, and depmap_statistics.csv with every n and test result.

Usage
    python UBE2Z_depmap_analysis.py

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
DATA = HERE / "data_downloaded_from_depmap"
OUT = HERE / "output"

CRISPR_DATASET = "CRISPR (DepMap Public 26Q3+Score, Chronos)"
DEP_CUTOFF = -0.75
Q_CUTOFF = 0.1
WNT_TARGETS = ["AXIN2", "SP5", "LGR5"]
CODEPENDENCY_HIGHLIGHT = ["CTNNB1", "TCF7L2", "UBA6", "UBR1", "CAPN15"]

RED = "#89171A"
GREY = "#818180"
LIGHT_RED = "lightcoral"
C2BBE1_RED = "darkred"

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "axes.linewidth": 1.2,
    "xtick.direction": "out", "ytick.direction": "out",
    "xtick.major.size": 5, "ytick.major.size": 5,
    "xtick.major.width": 1.2, "ytick.major.width": 1.2,
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "mathtext.fontset": "custom",
    "mathtext.it": "Arial:italic",
    "mathtext.rm": "Arial",
    # gene names are written as \mathbf{...}, rendered in Arial Italic
    "mathtext.bf": "Arial:italic",
})

STATS = []  # rows for depmap_statistics.csv


def record(analysis, test, **values):
    STATS.append({"analysis": analysis, "test": test, **values})


def italic(gene):
    return r"$\mathbf{" + gene + "}$"


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=600, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------

def load_gene_effect():
    df = pd.read_csv(DATA / "UBE2Z_gene_effect_26Q3.csv", index_col="depmap_id")
    col = next(c for c in df.columns if c.startswith("UBE2Z |"))
    return df.rename(columns={col: "UBE2Z"}).dropna(subset=["UBE2Z"])


def load_ctnnb1():
    df = pd.read_csv(DATA / "UBE2Z_vs_CTNNB1_gene_effect_26Q3.csv", index_col="depmap_id")
    rename = {next(c for c in df.columns if c.startswith(g + " |")): g for g in ("UBE2Z", "CTNNB1")}
    return df.rename(columns=rename).dropna(subset=["UBE2Z", "CTNNB1"])


def load_codependencies():
    df = pd.read_csv(DATA / "UBE2Z_codependencies_26Q3.csv", index_col="Gene/Compound")
    df = df[(df["Dataset"] == CRISPR_DATASET) & (df.index != "UBE2Z")]
    df = df[(df["Correlation"] > 0) & (df["Log10 q-value"] < np.log10(Q_CUTOFF))]
    df = df.sort_values("Correlation", ascending=False).copy()
    df["rank"] = np.arange(1, len(df) + 1)
    return df


def load_expression(ge):
    expr = pd.read_csv(DATA / "Wnt_target_expression_26Q3.csv", index_col=0)
    return expr.join(ge[["UBE2Z", "OncotreeLineage"]], how="inner")


# ---------------------------------------------------------------------------
# Gene effect distribution
# ---------------------------------------------------------------------------

def gene_effect_distribution(ge):
    n_dep = int((ge["UBE2Z"] < DEP_CUTOFF).sum())
    record("UBE2Z_gene_effect_distribution", "UBE2Z-dependent lines (gene effect < -0.75)",
           n_lines=len(ge), n_dependent=n_dep)

    fig, ax = plt.subplots(figsize=(3.5, 3))
    sns.kdeplot(ge["UBE2Z"], fill=True, color="grey", ax=ax)
    ax.axvline(DEP_CUTOFF, color=RED, linestyle="--", linewidth=1.5)
    trans = ax.get_xaxis_transform()
    ax.annotate("", xy=(-2.25, 0.53), xytext=(DEP_CUTOFF - 0.12, 0.53),
                xycoords=trans, textcoords=trans,
                arrowprops=dict(arrowstyle="-|>", color=RED, lw=1.2, mutation_scale=10))
    ax.text(-1.4, 0.58, f"Top {italic('UBE2Z')}\ndependent\ncell lines", transform=trans,
            ha="center", va="bottom", color=RED, fontsize=10, linespacing=1.0)
    ax.set_title(f"{italic('UBE2Z')} dependence across\nCancer DepMap cell lines")
    ax.set_xlabel(f"{italic('UBE2Z')} dependency score")
    ax.set_ylabel("Density")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    save(fig, "UBE2Z_gene_effect_distribution")


# ---------------------------------------------------------------------------
# Codependencies
# ---------------------------------------------------------------------------

def codependencies(codep):
    record("UBE2Z_codependencies", "positive CRISPR codependencies, q < 0.1", n_genes=len(codep))
    for gene in CODEPENDENCY_HIGHLIGHT:
        row = codep.loc[gene]
        record("UBE2Z_codependencies", f"codependency {gene}", rank=int(row["rank"]),
               r=row["Correlation"], q=10 ** row["Log10 q-value"])

    label_pos = {"CTNNB1": (14, 0.385), "TCF7L2": (16, 0.32), "UBA6": (31, 0.232),
                 "UBR1": (38, 0.204), "CAPN15": (45, 0.178)}
    label_text = {"TCF7L2": "TCF7L2/\nTCF4"}

    size = -codep["Log10 q-value"]
    size_max = size.max()
    scale = lambda s: s / size_max * 200 + 10

    fig, ax = plt.subplots(figsize=(3.5, 3))
    hl = codep.index.isin(CODEPENDENCY_HIGHLIGHT)
    ax.scatter(codep.loc[~hl, "rank"], codep.loc[~hl, "Correlation"], s=scale(size[~hl]),
               c=GREY, edgecolor="none", alpha=0.7, zorder=2)
    ax.scatter(codep.loc[hl, "rank"], codep.loc[hl, "Correlation"], s=scale(size[hl]),
               c=RED, edgecolor="black", linewidth=0.5, alpha=0.9, zorder=3)
    for gene in CODEPENDENCY_HIGHLIGHT:
        row = codep.loc[gene]
        ax.annotate(label_text.get(gene, gene), xy=(row["rank"], row["Correlation"]),
                    xytext=label_pos[gene], fontsize=10, fontstyle="italic", va="center", ha="left",
                    arrowprops=dict(arrowstyle="-", color="black", lw=0.8, shrinkA=2, shrinkB=6))

    for s in [2, 10, 20, 40]:
        ax.scatter([], [], s=scale(s), c=GREY, edgecolor="none", label=f"{s}")
    ax.legend(title="$-$Log$_{10}$(q-value)", labelspacing=1.1, borderpad=0.5,
              handletextpad=0.5, frameon=False, fontsize=8, title_fontsize=9, loc="upper right")
    ax.set_xlim(-4, len(codep) + 4)
    ax.set_ylim(top=0.41)
    ax.set_title(f"{italic('UBE2Z')} top codependencies\nin DepMap cell lines")
    ax.set_xlabel("Codependency rank")
    ax.set_ylabel(f"Correlation with {italic('UBE2Z')}")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    save(fig, "UBE2Z_codependencies")


# ---------------------------------------------------------------------------
# WNT target expression
# ---------------------------------------------------------------------------

def stars(p):
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "n.s."


def wnt_violins(df, genes, analysis, title, name):
    dep = df["UBE2Z"] < DEP_CUTOFF
    positions, width, margin = [0, 0.55], 0.45, 0.28

    fig, axes = plt.subplots(1, 3, figsize=(4.0, 3.2))
    for i, (ax, gene) in enumerate(zip(axes, genes)):
        a, b = df.loc[dep, gene].to_numpy(), df.loc[~dep, gene].to_numpy()
        p = stats.mannwhitneyu(a, b, alternative="two-sided").pvalue
        record(analysis, f"Mann-Whitney U, {gene}", n_dependent=len(a), n_remaining=len(b),
               median_dependent=np.median(a), median_remaining=np.median(b), p=p)

        parts = ax.violinplot([a, b], positions=positions, showmedians=False,
                              showextrema=False, widths=width, bw_method=0.3)
        for body, color in zip(parts["bodies"], [RED, GREY]):
            body.set_facecolor(color)
            body.set_edgecolor("black")
            body.set_linewidth(0.8)
            body.set_alpha(0.75)
        for x, vals in zip(positions, [a, b]):  # median (white circle) and IQR (bar)
            q1, med, q3 = np.percentile(vals, [25, 50, 75])
            ax.plot([x, x], [q1, q3], color="black", linewidth=0.8, zorder=4, solid_capstyle="round")
            ax.scatter([x], [med], color="white", edgecolor="black", s=22, zorder=5, linewidth=0.8)

        ax.set_title(italic(gene), fontsize=10, pad=2)
        ax.text(0.5, 0.995, stars(p), transform=ax.transAxes, ha="center", va="top", fontsize=10)
        ax.set_xticks(positions)
        ax.set_xticklabels(["+", "−"], fontsize=10)
        ax.set_xlim(positions[0] - margin, positions[1] + margin)
        ax.set_ylim(bottom=-0.2)
        ax.spines[["top", "right"]].set_visible(False)
        ax.tick_params(labelsize=9, width=0.8)
        for side in ("left", "bottom"):
            ax.spines[side].set_linewidth(0.8)
        if i == 0:
            ax.set_ylabel(r"Expression Log$_2$(TPM+1)", fontsize=10)

    plt.tight_layout(rect=[0.06, 0.04, 1, 0.9])
    fig.suptitle(title, fontsize=11, y=0.99)
    fig.text(0.55, 0.005, "DepMap cell lines", ha="center", va="bottom", fontsize=10)
    x0, y0 = axes[0].get_position().x0, axes[0].get_position().y0
    fig.text(x0 - 0.03, y0 - 0.035, f"{italic('UBE2Z')}\ndependent:", ha="right", va="top",
             fontsize=9, linespacing=0.95)
    save(fig, name)


def wnt_target_expression_all_lines(expr):
    wnt_violins(expr, WNT_TARGETS, "WNT_target_expression_all_lines",
                f"{italic('UBE2Z')} dependent DepMap cell lines\nexpress elevated Wnt targets",
                "WNT_target_expression_all_lines")


def wnt_target_expression_non_colorectal(expr):
    non_crc = expr[expr["OncotreeLineage"].notna() & (expr["OncotreeLineage"] != "Bowel")]
    wnt_violins(non_crc, ["SP5", "AXIN2", "LGR5"], "WNT_target_expression_non_colorectal",
                f"Wnt target expression in {italic('UBE2Z')} dependent\n"
                "DepMap cell lines (non-colorectal only)",
                "WNT_target_expression_non_colorectal")


# ---------------------------------------------------------------------------
# UBE2Z vs CTNNB1 gene effect, lineage
# ---------------------------------------------------------------------------

def ctnnb1_scatter(ax, sub, s_grey=14, s_dep=16, s_c2=55, label_fs=9, stat_fs=9):
    """Grey, remaining lines; light red, UBE2Z-dependent; dark red, C2BBe1."""
    dep = sub["UBE2Z"] < DEP_CUTOFF
    ax.scatter(sub.loc[~dep, "UBE2Z"], sub.loc[~dep, "CTNNB1"], s=s_grey, c=GREY,
               edgecolor="none", alpha=0.55, zorder=2)
    ax.scatter(sub.loc[dep, "UBE2Z"], sub.loc[dep, "CTNNB1"], s=s_dep, c=LIGHT_RED,
               edgecolor="none", alpha=0.9, zorder=3)
    for _, row in sub[sub["label"].str.upper() == "C2BBE1"].iterrows():
        ax.scatter(row["UBE2Z"], row["CTNNB1"], color=C2BBE1_RED, s=s_c2, zorder=5)
        ax.text(row["UBE2Z"] - 0.08, row["CTNNB1"], "C2BBe1", fontsize=label_fs,
                ha="right", va="bottom", zorder=6)

    r, p = stats.pearsonr(sub["UBE2Z"], sub["CTNNB1"])
    ax.axhline(0, color="lightgrey", linewidth=0.8, linestyle="--", zorder=0)
    ax.axvline(0, color="lightgrey", linewidth=0.8, linestyle="--", zorder=0)
    ax.axvline(DEP_CUTOFF, color=LIGHT_RED, linewidth=0.8, linestyle=":", zorder=1)
    ax.text(0.03, 0.03, f"n={len(sub)}\nr={r:.2f}", transform=ax.transAxes,
            fontsize=stat_fs, ha="left", va="bottom")
    ax.spines[["top", "right"]].set_visible(False)
    return r, p


def scatter_legend_handles():
    return [
        plt.Line2D([], [], marker="o", linestyle="none", color=LIGHT_RED, markersize=5,
                   label=f"{italic('UBE2Z')}-dependent"),
        plt.Line2D([], [], marker="o", linestyle="none", color=GREY, markersize=5, label="Remaining"),
    ]


def ctnnb1_all_lines(cd):
    fig, ax = plt.subplots(figsize=(3.6, 3.2))
    r, p = ctnnb1_scatter(ax, cd)
    record("UBE2Z_vs_CTNNB1_all_lines", "Pearson, UBE2Z vs CTNNB1, all lines", n_lines=len(cd), r=r, p=p)
    ax.legend(handles=scatter_legend_handles(), loc="upper left", fontsize=8, frameon=True,
              edgecolor="black", fancybox=False, handletextpad=0.2, borderpad=0.4,
              labelspacing=0.3).get_frame().set_linewidth(0.6)
    ax.set_title(f"{italic('UBE2Z')} vs. {italic('CTNNB1')} dependency\n"
                 "in DepMap cell line collection", fontsize=11)
    ax.set_xlabel(f"{italic('UBE2Z')} dependency score")
    ax.set_ylabel(f"{italic('CTNNB1')} dependency score")
    fig.tight_layout()
    save(fig, "UBE2Z_vs_CTNNB1_all_lines")


def lineage_composition(cd, min_dep=2):
    dep = cd["UBE2Z"] < DEP_CUTOFF
    dep_counts = cd.loc[dep, "OncotreeLineage"].value_counts()
    rest_counts = cd.loc[~dep, "OncotreeLineage"].value_counts()
    table = pd.DataFrame({"dep_n": dep_counts,
                          "dep_pct": dep_counts / dep.sum() * 100,
                          "rest_pct": rest_counts / (~dep).sum() * 100}).fillna(0)
    shown = table[table["dep_n"] >= min_dep].rename_axis("lineage").reset_index()
    shown = shown.sort_values(["dep_n", "lineage"], ascending=[False, True]).set_index("lineage")
    shown = shown.iloc[::-1]  # largest at the top of the plot

    n_bowel_dep, n_bowel_rest = dep_counts.get("Bowel", 0), rest_counts.get("Bowel", 0)
    odds, p = stats.fisher_exact([[n_bowel_dep, dep.sum() - n_bowel_dep],
                                  [n_bowel_rest, (~dep).sum() - n_bowel_rest]])
    record("lineage_composition", "Fisher's exact, Bowel lineage in dependent vs remaining lines",
           n_dependent=int(dep.sum()), n_remaining=int((~dep).sum()),
           n_bowel_dependent=int(n_bowel_dep), n_bowel_remaining=int(n_bowel_rest),
           odds_ratio=odds, p=p)

    fig, ax = plt.subplots(figsize=(3.6, 3.8))
    y, h = np.arange(len(shown)), 0.41
    ax.barh(y + h / 2, shown["dep_pct"], height=h, color=RED, edgecolor="none", zorder=3,
            label=f"{italic('UBE2Z')}-dependent")
    ax.barh(y - h / 2, shown["rest_pct"], height=h, color=GREY, edgecolor="none", zorder=3,
            label="Remaining")
    ax.set_yticks(y)
    ax.set_yticklabels(shown.index, fontsize=9)
    ax.set_ylim(-0.6, len(shown) - 0.4)
    ax.set_xlabel(f"% of {italic('UBE2Z')}-dependent or remaining lines", fontsize=10)
    ax.xaxis.set_major_locator(mpl.ticker.MultipleLocator(10))
    ax.set_title(f"{italic('UBE2Z')}-dependent vs. remaining\nDepMap cell lines: "
                 f"lineages with ≥{min_dep} dependent lines", fontsize=11)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(fontsize=8, frameon=True, edgecolor="black", fancybox=False, loc="center right",
              bbox_to_anchor=(1.0, 0.485), handlelength=1.5).get_frame().set_linewidth(0.6)
    fig.tight_layout()
    save(fig, "lineage_composition")


def ctnnb1_by_lineage(cd):
    crc = cd[cd["OncotreeLineage"] == "Bowel"]
    non_crc = cd[cd["OncotreeLineage"].notna() & (cd["OncotreeLineage"] != "Bowel")]
    xlim = (cd["UBE2Z"].min() - 0.1, cd["UBE2Z"].max() + 0.1)

    fig, axes = plt.subplots(2, 1, figsize=(3.6, 3.8), sharex=True)
    for ax, (title, sub) in zip(axes, [("Colorectal only", crc), ("Non-colorectal only", non_crc)]):
        r, p = ctnnb1_scatter(ax, sub, s_grey=10, s_dep=12, s_c2=40, label_fs=7, stat_fs=8)
        record("UBE2Z_vs_CTNNB1_by_lineage", f"Pearson, UBE2Z vs CTNNB1, {title.lower()}", n_lines=len(sub),
               n_dependent=int((sub["UBE2Z"] < DEP_CUTOFF).sum()), r=r, p=p)
        ax.text(0.03, 0.95, title, transform=ax.transAxes, fontsize=9, ha="left", va="top")
        ax.set_xlim(xlim)
        ax.tick_params(labelsize=8)
    axes[1].set_xlabel(f"{italic('UBE2Z')} dependency score")
    fig.supylabel(f"{italic('CTNNB1')} dependency score", fontsize=10, x=0.03)
    fig.legend(handles=scatter_legend_handles(), loc="upper center", ncol=2, fontsize=8,
               frameon=False, handletextpad=0.1, columnspacing=1.0, bbox_to_anchor=(0.57, 0.875))
    fig.suptitle(f"{italic('UBE2Z')} vs. {italic('CTNNB1')} dependency\n"
                 "by DepMap cell line lineage", fontsize=11, y=0.99)
    fig.subplots_adjust(left=0.2, right=0.97, bottom=0.12, top=0.8, hspace=0.12)
    save(fig, "UBE2Z_vs_CTNNB1_by_lineage")


# ---------------------------------------------------------------------------

def main():
    OUT.mkdir(exist_ok=True)
    ge = load_gene_effect()
    expr = load_expression(ge)
    cd = load_ctnnb1()

    gene_effect_distribution(ge)
    codependencies(load_codependencies())
    wnt_target_expression_all_lines(expr)
    ctnnb1_all_lines(cd)
    lineage_composition(cd)
    ctnnb1_by_lineage(cd)
    wnt_target_expression_non_colorectal(expr)

    table = pd.DataFrame(STATS)
    table.to_csv(OUT / "depmap_statistics.csv", index=False)
    with pd.option_context("display.width", 200, "display.max_columns", None,
                           "display.float_format", "{:.3g}".format):
        print(table.dropna(axis=1, how="all").fillna("").to_string(index=False))


if __name__ == "__main__":
    main()
