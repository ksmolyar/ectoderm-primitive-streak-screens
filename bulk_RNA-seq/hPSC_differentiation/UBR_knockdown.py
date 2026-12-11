"""
Bulk RNA-seq of UBE2Z, UBR1, UBR2, UBR3 and UBR1 + UBR2 CRISPRi knockdowns at 24 h of
primitive streak differentiation (n = 3 per condition). Sequenced by Plasmidsaurus.

Inputs (data/)
    CPM_UBR_knockdown.csv               counts per million for the genes analysed;
                                        columns <condition>_rep<n>
    WNT_targets_primitive_streak_set.csv  the 26-gene primitive streak WNT target set

Analyses (output/)
    WNT_targets_UBR_knockdown_heatmap   WNT target genes with lower mean expression in UBE2Z
                                        knockdown than in control; log2FC vs mean control,
                                        averaged per condition. Control first; knockdowns
                                        ordered by hierarchical clustering (average linkage,
                                        1 - Pearson r) on all 26 genes of the WNT target set.
    knockdown_UBE2Z_UBR                 target mRNA relative to control (CPM / mean control CPM),
                                        mean +/- SEM; two-sided Welch's t-test vs control,
                                        Holm-Sidak-corrected within each panel

Usage
    python UBR_knockdown.py

Requires: pandas, numpy, scipy, matplotlib.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import dendrogram, linkage
from scipy.spatial.distance import squareform

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
OUT = HERE / "output"

CONDITIONS = ["Control", "UBE2Z", "UBR1", "UBR2", "UBR3", "UBR1+UBR2"]
KNOCKDOWN_PANELS = {  # gene: conditions compared with control
    "UBE2Z": ["UBE2Z"],
    "UBR1": ["UBR1", "UBR1+UBR2"],
    "UBR2": ["UBR2", "UBR1+UBR2"],
    "UBR3": ["UBR3"],
}
COLORS = {"Control": "#BFBFBF", "UBE2Z": "#931A1D", "UBR1": "#E3A0A0", "UBR2": "#E3A0A0",
          "UBR3": "#E3A0A0", "UBR1+UBR2": "#E3A0A0"}

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.bf": "Arial:italic",
})


def italic(text):
    return "+".join(r"$\mathbf{" + g + "}$" for g in text.split("+"))


def stars(p):
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"


def holm_sidak(p):
    p = np.asarray(p, float)
    adj, running = np.empty(len(p)), 0.0
    for rank, i in enumerate(np.argsort(p)):
        running = max(running, 1 - (1 - p[i]) ** (len(p) - rank))
        adj[i] = running
    return adj


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def load():
    cpm = pd.read_csv(DATA / "CPM_UBR_knockdown.csv").drop(columns="gene_id").set_index("gene_name")
    condition = pd.Series({c: c.rsplit("_rep", 1)[0] for c in cpm.columns})
    return cpm, condition


def wnt_heatmap(cpm, condition):
    wnt = pd.read_csv(DATA / "WNT_targets_primitive_streak_set.csv")["gene"]
    log_cpm = np.log2(cpm.loc[cpm.index.intersection(wnt)] + 1)
    ctrl = log_cpm[condition.index[condition == "Control"]].mean(axis=1)
    l2fc = log_cpm.sub(ctrl, axis=0).T.groupby(condition).mean().T[CONDITIONS]
    genes = l2fc["UBE2Z"][l2fc["UBE2Z"] < 0].sort_values().index

    # cluster the knockdowns on the full WNT target set (Control is all zeros by construction)
    kd = [c for c in CONDITIONS if c != "Control"]
    d = 1 - np.corrcoef(l2fc[kd].T.values)
    np.fill_diagonal(d, 0)
    z = linkage(squareform((d + d.T) / 2, checks=False), method="average")
    leaves = dendrogram(z, no_plot=True)["leaves"]
    rows = ["Control"] + [kd[i] for i in leaves]
    mat = l2fc.loc[genes, rows].T                # conditions x genes
    mat.to_csv(OUT / "WNT_targets_UBR_knockdown_heatmap.csv", float_format="%.4f")

    fig, (ax, axd) = plt.subplots(1, 2, figsize=(6, 2.6),
                                  gridspec_kw={"width_ratios": [1, 0.12], "wspace": 0.02})
    im = ax.imshow(mat.values, aspect="auto", cmap="RdBu_r", vmin=-0.5, vmax=0.5,
                   interpolation="nearest")
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([n if n == "Control" else italic(n) for n in rows])
    ax.set_xticks([])
    ax.set_xlabel("Relative WNT target gene expression")
    for s in ax.spines.values():
        s.set_visible(False)
    # scipy draws leaf i at y = 5 + 10 i; invert so leaf 0 sits under the Control row
    dendrogram(z, orientation="right", ax=axd, color_threshold=0, above_threshold_color="black",
               no_labels=True)
    axd.set_ylim(10 * len(kd), -10)   # the extra slot at the top is the Control row
    axd.axis("off")
    cbar = fig.colorbar(im, ax=axd, shrink=0.6, pad=0.3)
    cbar.set_label(r"Log$_2$FC vs. control", fontsize=8)
    save(fig, "WNT_targets_UBR_knockdown_heatmap")
    return list(genes)


def knockdown(cpm, condition):
    fig, axes = plt.subplots(1, len(KNOCKDOWN_PANELS), figsize=(7, 2.8))
    rows = []
    for ax, (gene, kds) in zip(axes, KNOCKDOWN_PANELS.items()):
        ctrl_mean = cpm.loc[gene, condition.index[condition == "Control"]].mean()
        groups = ["Control"] + kds
        vals = {g: cpm.loc[gene, condition.index[condition == g]].to_numpy(float) / ctrl_mean
                for g in groups}
        p = [stats.ttest_ind(vals["Control"], vals[g], equal_var=False).pvalue for g in kds]
        p_adj = holm_sidak(p)
        for g, pr, pa in zip(kds, p, p_adj):
            rows.append({"gene": gene, "comparison": f"Control vs {g}", "p_Welch": pr,
                         "p_Holm_Sidak": pa, "significance": stars(pa)})
        for i, g in enumerate(groups):
            v = vals[g]
            ax.bar(i, v.mean(), yerr=v.std(ddof=1) / np.sqrt(len(v)), color=COLORS[g],
                   edgecolor="black", lw=0.8, width=0.6, capsize=3, zorder=2)
            ax.scatter(np.full(len(v), i), v, s=12, c="black", zorder=3)
        top = max(v.max() for v in vals.values())
        for k, (g, pa) in enumerate(zip(kds, p_adj), start=1):
            y = top * (1.08 + 0.12 * (k - 1))
            ax.plot([0, k], [y, y], color="black", lw=0.8)
            ax.text(k / 2, y, stars(pa), ha="center", va="bottom", fontsize=9)
        ax.set_xticks(range(len(groups)))
        ax.set_xticklabels([g if g == "Control" else italic(g) for g in groups], rotation=90)
        ax.set_title(italic(gene), fontsize=10)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylabel("Expression relative\nto control")
    fig.tight_layout()
    save(fig, "knockdown_UBE2Z_UBR")
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "knockdown_UBE2Z_UBR_stats.csv", index=False, float_format="%.4g")
    return table


def main():
    OUT.mkdir(exist_ok=True)
    cpm, condition = load()
    genes = wnt_heatmap(cpm, condition)
    print(f"{len(genes)} of 26 primitive streak WNT targets lower in UBE2Z knockdown")
    print(knockdown(cpm, condition).to_string(index=False))


if __name__ == "__main__":
    main()
