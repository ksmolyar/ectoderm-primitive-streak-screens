"""
Bulk RNA-seq of wild-type and CRISPRi H1 hPSCs, undifferentiated and after 24 h of
ectoderm or primitive streak differentiation (n = 3 independent differentiations per
genotype and cell type). Sequenced by Plasmidsaurus.

Input
    data/CPM_WT_vs_CRISPRi.csv   counts per million for genes with CPM >= 1 in at least one
                                 sample; columns <genotype>_<cell type>_rep<n>

Analyses (output/)
    PCA_WT_vs_CRISPRi            PCA of log2(CPM + 1) for the 500 most variable genes,
                                 each gene standardized across samples
    marker_heatmap_WT_vs_CRISPRi ectoderm, primitive streak and pluripotency markers,
                                 row z-scores of log2(CPM + 1); columns ordered by
                                 hierarchical clustering (average linkage, Euclidean)

Usage
    python WT_vs_CRISPRi.py

Requires: pandas, numpy, scikit-learn, matplotlib, seaborn.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.patches import Ellipse
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "CPM_WT_vs_CRISPRi.csv"
OUT = HERE / "output"

N_TOP = 500
CELL_COLORS = {"hPSC": "#7A7A7A", "ectoderm": "#4A7AB7", "primitive_streak": "#D87560"}
CELL_NAMES = {"hPSC": "hPSC", "ectoderm": "Ectoderm", "primitive_streak": "Primitive streak"}
MARKERS = {
    "Ectoderm": ["CRABP2", "CKB", "NES", "SOX21"],
    "Primitive streak": ["NODAL", "WNT3", "EOMES", "TBXT", "DKK1", "MIXL1"],
    "Pluripotency": ["GDF3", "NANOG", "FOXD3", "SOX2"],
}

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42,
})


def load():
    cpm = pd.read_csv(DATA).set_index("gene_id")
    names = cpm.pop("gene_name")
    meta = pd.DataFrame([c.rsplit("_rep", 1)[0].split("_", 1) for c in cpm.columns],
                        index=cpm.columns, columns=["genotype", "cell_type"])
    return cpm, names, meta


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def pca_plot(cpm, meta):
    log_cpm = np.log2(cpm + 1)
    top = log_cpm.var(axis=1).sort_values(ascending=False).index[:N_TOP]
    X = StandardScaler().fit_transform(log_cpm.loc[top].T.values)
    pca = PCA(n_components=2).fit(X)
    pcs = pd.DataFrame(pca.transform(X), index=cpm.columns, columns=["PC1", "PC2"]).join(meta)
    # the sign of a principal component is arbitrary; orient so primitive streak has positive
    # PC1 and hPSCs positive PC2
    if pcs.loc[pcs.cell_type == "primitive_streak", "PC1"].mean() < 0:
        pcs["PC1"] *= -1
    if pcs.loc[pcs.cell_type == "hPSC", "PC2"].mean() < 0:
        pcs["PC2"] *= -1
    var = pca.explained_variance_ratio_ * 100
    pcs.to_csv(OUT / "PCA_WT_vs_CRISPRi.csv")

    fig, ax = plt.subplots(figsize=(4.5, 3.25))
    for ct, color in CELL_COLORS.items():
        pts = pcs[pcs["cell_type"] == ct]
        ax.add_patch(Ellipse((pts.PC1.mean(), pts.PC2.mean()),
                             max(np.ptp(pts.PC1) * 1.8, 3), max(np.ptp(pts.PC2) * 1.8, 3),
                             facecolor=color, alpha=0.10, edgecolor="none", zorder=1))
        wt, cri = pts[pts.genotype == "WT"], pts[pts.genotype == "CRISPRi"]
        ax.scatter(wt.PC1, wt.PC2, s=300, facecolor=color, edgecolor="#222222", lw=0.6, zorder=3,
                   label=f"{CELL_NAMES[ct]}, WT")
        ax.scatter(cri.PC1, cri.PC2, s=150, facecolor="white", edgecolor=color, lw=1.6, zorder=3,
                   label=f"{CELL_NAMES[ct]}, CRISPRi")
    ax.set_xlabel(f"PC1 ({var[0]:.0f}%)", fontsize=12)
    ax.set_ylabel(f"PC2 ({var[1]:.0f}%)", fontsize=12)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=8, bbox_to_anchor=(1.02, 1), loc="upper left",
              markerscale=0.5)
    fig.tight_layout()
    save(fig, "PCA_WT_vs_CRISPRi")
    return var


def marker_heatmap(cpm, names, meta):
    genes = [g for group in MARKERS.values() for g in group]
    expr = cpm.groupby(names).sum().loc[genes]
    log_cpm = np.log2(expr + 1)
    z = log_cpm.sub(log_cpm.mean(axis=1), axis=0).div(log_cpm.std(axis=1), axis=0)
    z.to_csv(OUT / "marker_heatmap_WT_vs_CRISPRi.csv", float_format="%.4f")

    col_colors = meta["cell_type"].map(CELL_COLORS).rename("Cell type")
    geno_colors = meta["genotype"].map({"WT": "#222222", "CRISPRi": "#FFFFFF"}).rename("Genotype")
    g = sns.clustermap(z.clip(-2, 2), cmap="RdBu_r", center=0, vmin=-2, vmax=2,
                       row_cluster=False, col_cluster=True, method="average", metric="euclidean",
                       col_colors=pd.concat([col_colors, geno_colors], axis=1),
                       linewidths=0, xticklabels=False, yticklabels=True, figsize=(6, 5.5),
                       dendrogram_ratio=(0.02, 0.12), cbar_pos=(1.0, 0.35, 0.03, 0.25),
                       cbar_kws={"label": "z-score (log$_2$ CPM)"})
    plt.setp(g.ax_heatmap.get_yticklabels(), fontstyle="italic")
    g.ax_heatmap.set_ylabel("")
    bounds = np.cumsum([len(v) for v in MARKERS.values()])[:-1]
    for b in bounds:
        g.ax_heatmap.axhline(b, color="white", lw=2)
    g.savefig(OUT / "marker_heatmap_WT_vs_CRISPRi.pdf", bbox_inches="tight")
    g.savefig(OUT / "marker_heatmap_WT_vs_CRISPRi.png", dpi=300, bbox_inches="tight")
    plt.close(g.fig)


def main():
    OUT.mkdir(exist_ok=True)
    cpm, names, meta = load()
    var = pca_plot(cpm, meta)
    print(f"{cpm.shape[1]} samples, {cpm.shape[0]} genes; PC1 {var[0]:.1f}%, PC2 {var[1]:.1f}%")
    marker_heatmap(cpm, names, meta)


if __name__ == "__main__":
    main()
