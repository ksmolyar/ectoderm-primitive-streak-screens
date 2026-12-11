"""
Bulk RNA-seq of CRISPRi knockdowns in C2BBe1 colorectal carcinoma cells.

CRISPRi C2BBe1 cells carried two non-targeting control sgRNAs or two sgRNAs each
against UBE2Z, UBA6 or CTNNB1 (n = 3 replicates per sgRNA). RNA was collected after
5, 9, 11 or 16 days of knockdown and sequenced by Plasmidsaurus. Differential
expression (knockdown vs control sgRNAs) was computed in the Plasmidsaurus pipeline
with edgeR (quasi-likelihood F-test, Benjamini-Hochberg FDR).

Inputs (data/)
    DE_<target>_KD_day<N>.csv         edgeR results: EnsemblID, gene_name, logFC, PValue, FDR
    DE_CTNNB1_sgRNA2_KD_day5.csv      as above, CTNNB1 sgRNA 2 (the stronger knockdown) alone
    GSEA_Hallmark_UBE2Z_KD_day9.csv   preranked GSEA of UBE2Z KD (day 9), MSigDB Hallmark
    CPM_day5.csv, CPM_day11.csv       counts per million per sample for the genes plotted;
                                      columns <target>_sg<1|2>_rep<n>
    WNT_targets_curated_Wnt_homepage.csv
                                      117 curated WNT/beta-catenin targets (wnt.stanford.edu)

Analyses (output/<name>.*)
    C2BBe1_WNT_target_set             curated WNT targets significantly down after CTNNB1 KD
                                      (day 5; FDR < 0.05, logFC < 0)
    volcano_UBE2Z_KD_day9_WNT         UBE2Z KD (day 9), WNT target set highlighted; Fisher's
                                      exact test for enrichment of WNT targets among
                                      significantly downregulated genes
    volcano_UBE2Z_KD_day9_markers     as above, stem/progenitor and enterocyte markers highlighted
    volcano_CTNNB1_KD_day5_WNT        CTNNB1 KD (day 5), WNT target set highlighted
    volcano_UBA6_KD_day16_WNT         UBA6 KD (day 16), WNT target set highlighted
    UBE2Z_vs_CTNNB1_KD_day5           log2FC of UBE2Z KD vs CTNNB1 KD (sgRNA 2), day 5; Pearson r
    GSEA_Hallmark_UBE2Z_KD_day9       Hallmark sets with FDR < 0.01 (selected sets)
    knockdown_CPM_day5                CPM of UBE2Z, UBA6, CTNNB1 per sgRNA (mean +/- SEM)
    WNT_target_heatmap_day11          WNT target set, log2FC per sgRNA vs control
    marker_heatmap_day5, marker_heatmap_day11
                                      stem/progenitor and enterocyte markers, log2FC per sgRNA

    Volcano thresholds: FDR = 0.05, |log2FC| = 0.25. "Significantly downregulated" means
    FDR < 0.05 and log2FC < -0.25. Heatmap log2FC = log2((mean CPM of the sgRNA's
    replicates + 1) / (mean CPM of all control replicates + 1)).

Usage
    python C2BBe1_RNA-seq.py

Requires: pandas, numpy, scipy, matplotlib, adjustText.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.colors as mcolors
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from adjustText import adjust_text
from scipy import stats

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
OUT = HERE / "output"

FDR_T, LFC_T = 0.05, 0.25
GREY, WNT_RED = "#BBBCBB", "#7F3D1B"
STEM, ENTERO = "#7163AC", "#D28C29"
TARGET_COLORS = {"Control": "#BCBCBC", "UBE2Z": "#931A1D", "UBA6": "#C766A8", "CTNNB1": "#4A7FC1"}
TARGETS = ["Control", "UBE2Z", "UBA6", "CTNNB1"]

STEM_MARKERS = ["MYC", "LGR5", "OLFM4", "SOX9", "CD44", "PCNA"]
ENTERO_MARKERS = ["SI", "VIL1", "ALPI", "FABP2", "SLC5A1", "ACE2", "LCT", "ANPEP"]
HEATMAP_STEM = ["MYC", "LGR5", "ASCL2", "SOX9", "CD44", "PCNA"]
HEATMAP_ENTERO = ["SI", "VIL1", "ALPI", "FABP2", "ACE2", "LCT", "ANPEP"]
WNT_LABELS = ["AXIN2", "SP5", "DKK1", "DKK3", "MYC", "NKD1", "RNF43"]
HEATMAP_WNT_LABELS = ["MYC", "CD44", "TNFRSF19", "NKD1", "LGR5", "CCND1", "SOX9", "AXIN2"]

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    # gene names are written as \mathbf{...}, rendered in Arial Italic, so that digits are
    # italic too (mathtext's own \it keeps digits upright)
    "mathtext.bf": "Arial:italic",
})


def italic(gene):
    return r"$\mathbf{" + gene + "}$"


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def load_de(name):
    d = pd.read_csv(DATA / f"{name}.csv")
    d["neg_log10_FDR"] = -np.log10(d["FDR"])
    return d


def style_axes(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.tick_params(length=5, width=1.0)


# ---------------------------------------------------------------------------
# WNT target set and enrichment
# ---------------------------------------------------------------------------

def c2bbe1_wnt_target_set():
    curated = pd.read_csv(DATA / "WNT_targets_curated_Wnt_homepage.csv")["gene"]
    de = load_de("DE_CTNNB1_KD_day5")
    hits = de[de["gene_name"].isin(curated) & (de["FDR"] < FDR_T) & (de["logFC"] < 0)]
    hits = hits.sort_values("logFC")[["gene_name", "EnsemblID", "logFC", "PValue", "FDR"]]
    hits.to_csv(OUT / "C2BBe1_WNT_target_set.csv", index=False, float_format="%.6g")
    return list(hits["gene_name"])


def wnt_enrichment(de, wnt):
    """Fisher's exact test: WNT targets among significantly downregulated genes.
    One row per gene name."""
    d = de.drop_duplicates("gene_name")
    down = (d["FDR"] < FDR_T) & (d["logFC"] < -LFC_T)
    is_wnt = d["gene_name"].isin(wnt)
    a, n = int((down & is_wnt).sum()), int(is_wnt.sum())
    t, total = int(down.sum()), len(d)
    odds, p = stats.fisher_exact([[a, n - a], [t - a, total - n - (t - a)]])
    return pd.DataFrame([{
        "WNT_targets_down": a, "WNT_targets_detected": n,
        "all_genes_down": t, "all_genes_detected": total,
        "odds_ratio": odds, "p_value_two_sided_Fisher": p}])


# ---------------------------------------------------------------------------
# Volcano plots
# ---------------------------------------------------------------------------

def volcano(de, target, highlight, labels, name, xlabel_target=None):
    """highlight: {gene: color}. labels: genes to label. The CRISPRi target is black."""
    fig, ax = plt.subplots(figsize=(4.25, 3.75))
    ax.scatter(de["logFC"], de["neg_log10_FDR"], s=8, c=GREY, alpha=0.6, linewidths=0,
               zorder=1, rasterized=True)
    hl = de[de["gene_name"].isin(highlight)]
    ax.scatter(hl["logFC"], hl["neg_log10_FDR"], s=30, c=hl["gene_name"].map(highlight),
               edgecolors="black", linewidths=0.8, zorder=5)
    tg = de[de["gene_name"] == target]
    ax.scatter(tg["logFC"], tg["neg_log10_FDR"], s=30, c="black", zorder=6)

    ax.axhline(-np.log10(FDR_T), ls="--", color="grey", lw=0.8, zorder=0)
    for x in (-LFC_T, LFC_T):
        ax.axvline(x, ls="--", color="grey", lw=0.8, zorder=0)

    lab = de[de["gene_name"].isin(set(labels) | {target})].drop_duplicates("gene_name")
    texts = [ax.text(r.logFC, r.neg_log10_FDR, r.gene_name, fontsize=10, fontstyle="italic",
                     fontweight="bold" if r.gene_name == target else "normal", zorder=10,
                     path_effects=[pe.withStroke(linewidth=1, foreground="white")])
             for r in lab.itertuples()]
    adjust_text(texts, ax=ax, x=list(lab["logFC"]), y=list(lab["neg_log10_FDR"]),
                arrowprops=dict(arrowstyle="-", lw=0.6, color="grey"))

    ax.set_xlabel(f"Log$_2$({italic(xlabel_target or target)} KD / Control)", fontsize=12)
    ax.set_ylabel(r"$-$Log$_{10}$(adj. p-value)", fontsize=12)
    style_axes(ax)
    fig.tight_layout()
    save(fig, name)


# ---------------------------------------------------------------------------
# Scatter, GSEA, knockdown
# ---------------------------------------------------------------------------

def ube2z_vs_ctnnb1_day5():
    ctnnb1 = load_de("DE_CTNNB1_sgRNA2_KD_day5")
    ube2z = load_de("DE_UBE2Z_KD_day5")
    m = ctnnb1.merge(ube2z, on="EnsemblID", suffixes=("_CTNNB1", "_UBE2Z")).dropna(
        subset=["logFC_CTNNB1", "logFC_UBE2Z"])
    r, p = stats.pearsonr(m["logFC_CTNNB1"], m["logFC_UBE2Z"])

    fig, ax = plt.subplots(figsize=(4.5, 4))
    ax.scatter(m["logFC_CTNNB1"], m["logFC_UBE2Z"], s=4, c=GREY, alpha=0.7, linewidths=0,
               rasterized=True)
    texts, xs, ys = [], [], []
    for genes, color, label in [(STEM_MARKERS, STEM, "Stem/progenitor marker"),
                                (ENTERO_MARKERS, ENTERO, "Enterocyte marker"),
                                (["CTNNB1", "UBE2Z"], "black", "CRISPRi target")]:
        sub = m[m["gene_name_CTNNB1"].isin(genes)]
        ax.scatter(sub["logFC_CTNNB1"], sub["logFC_UBE2Z"], s=35, c=color, edgecolors="black",
                   linewidths=0.5, zorder=5, label=label)
        for row in sub.itertuples():
            texts.append(ax.text(row.logFC_CTNNB1, row.logFC_UBE2Z, row.gene_name_CTNNB1,
                                 fontsize=9, fontstyle="italic", zorder=10))
            xs.append(row.logFC_CTNNB1)
            ys.append(row.logFC_UBE2Z)
    adjust_text(texts, ax=ax, x=xs, y=ys, arrowprops=dict(arrowstyle="-", lw=0.5, color="grey"))
    ax.axhline(0, color="grey", ls="--", lw=0.8, zorder=0)
    ax.axvline(0, color="grey", ls="--", lw=0.8, zorder=0)
    ax.text(0.04, 0.04, f"r = {r:.3f}", transform=ax.transAxes, fontsize=10, fontstyle="italic")
    ax.legend(frameon=True, fontsize=8, loc="upper left")
    ax.set_xlabel(f"Log$_2$({italic('CTNNB1')} KD / Control)", fontsize=12)
    ax.set_ylabel(f"Log$_2$({italic('UBE2Z')} KD / Control)", fontsize=12)
    style_axes(ax)
    fig.tight_layout()
    save(fig, "UBE2Z_vs_CTNNB1_KD_day5")
    return pd.DataFrame([{"genes": len(m), "pearson_r": r, "p_value": p}])


def gsea_hallmark_ube2z_day9():
    g = pd.read_csv(DATA / "GSEA_Hallmark_UBE2Z_KD_day9.csv")
    keep = ["E2F Targets", "MYC Targets V1", "MYC Targets V2", "G2M Checkpoint",
            "MTORC1 Signaling", "KRAS Signaling DN", "Coagulation", "Bile Acid Metabolism",
            "Apical Junction"]
    sel = g[g["TERM"].isin(keep) & (g["FDR_Q_VAL"] < 0.01)].sort_values("NES").copy()
    missing = set(keep) - set(sel["TERM"])
    if missing:
        raise ValueError(f"Hallmark sets not found or FDR >= 0.01: {missing}")
    # FDR reported as 0 is below the permutation resolution; shown in the ">10" size class
    sel["neg_log10_FDR"] = -np.log10(sel["FDR_Q_VAL"].clip(lower=1e-10)).clip(upper=10)
    scale = lambda v: 60 + 140 * (np.asarray(v) - 1) / 9

    fig, ax = plt.subplots(figsize=(2.9, 3.2))
    ax.scatter(sel["NES"], sel["TERM"], s=scale(sel["neg_log10_FDR"]),
               c=np.where(sel["NES"] < 0, STEM, ENTERO), edgecolors="none", alpha=0.85, zorder=3)
    ax.axvline(0, color="lightgrey", ls="--", lw=1, zorder=0)
    ax.set_xlim(-4, 3)
    ax.set_ylim(-0.75, len(sel) - 0.25)
    handles = [ax.scatter([], [], s=scale(v), c="grey", edgecolors="none") for v in (1, 2, 5, 10)]
    ax.legend(handles, ["1", "2", "5", ">10"], title=r"$-$Log$_{10}$ FDR", frameon=True,
              bbox_to_anchor=(1.05, 1), loc="upper left", labelspacing=0.8)
    ax.set_xlabel("Normalized Enrichment Score")
    style_axes(ax)
    save(fig, "GSEA_Hallmark_UBE2Z_KD_day9")
    sel.drop(columns="LEAD_GENES").to_csv(OUT / "GSEA_Hallmark_UBE2Z_KD_day9.csv", index=False)


def load_cpm(day):
    cpm = pd.read_csv(DATA / f"CPM_day{day}.csv").drop_duplicates("gene_name").set_index("gene_name")
    return cpm.drop(columns="gene_id")


def sgrna_columns(cpm):
    """{'UBE2Z_sg1': [replicate columns], ...} in TARGETS order."""
    groups = {}
    for target in TARGETS:
        for sg in (1, 2):
            cols = [c for c in cpm.columns if c.startswith(f"{target}_sg{sg}_")]
            if cols:
                groups[f"{target}_sg{sg}"] = cols
    return groups


def knockdown_cpm_day5():
    cpm = load_cpm(5)
    groups = sgrna_columns(cpm)
    fig, axes = plt.subplots(1, 3, figsize=(6, 3))
    for ax, target in zip(axes, ["UBE2Z", "UBA6", "CTNNB1"]):
        bars = [k for k in groups if k.startswith(("Control", target))]
        for i, k in enumerate(bars):
            v = cpm.loc[target, groups[k]].to_numpy(float)
            color = TARGET_COLORS["Control" if k.startswith("Control") else target]
            ax.bar(i, v.mean(), yerr=v.std(ddof=1) / np.sqrt(len(v)), capsize=3, color=color,
                   edgecolor="black", linewidth=0.8, width=0.65, zorder=2)
            ax.scatter(np.full(len(v), i), v, s=12, c="black", zorder=3)
        ax.set_xticks(range(len(bars)))
        ax.set_xticklabels([k.split("_sg")[1] for k in bars])
        ax.set_xlabel("Control   " + target, fontsize=9)
        ax.set_title(italic(target), fontsize=11)
        style_axes(ax)
    axes[0].set_ylabel("Gene expression (CPM)")
    fig.tight_layout()
    save(fig, "knockdown_CPM_day5")


# ---------------------------------------------------------------------------
# Heatmaps
# ---------------------------------------------------------------------------

def log2fc_per_sgrna(cpm, genes):
    groups = sgrna_columns(cpm)
    genes = [g for g in genes if g in cpm.index]
    ctrl_cols = [c for k, cols in groups.items() if k.startswith("Control") for c in cols]
    ctrl = cpm.loc[genes, ctrl_cols].mean(axis=1)
    return pd.DataFrame({k: np.log2((cpm.loc[genes, cols].mean(axis=1) + 1) / (ctrl + 1))
                         for k, cols in groups.items()})


def heatmap(mat, name, title, row_colors=None, label_rows=None, figsize=(4.2, 4.5)):
    fig, ax = plt.subplots(figsize=figsize)
    norm = mcolors.TwoSlopeNorm(vmin=-2, vcenter=0, vmax=2)
    im = ax.imshow(mat.values, aspect="auto", cmap="RdBu_r", norm=norm, interpolation="nearest")
    ax.set_xticks(range(mat.shape[1]))
    ax.set_xticklabels([c.split("_sg")[1] for c in mat.columns], fontsize=8)
    targets = [c.split("_sg")[0] for c in mat.columns]
    for i, t in enumerate(targets):
        ax.add_patch(plt.Rectangle((i - 0.5, mat.shape[0] - 0.5), 1, 0.5, color=TARGET_COLORS[t],
                                   clip_on=False, transform=ax.transData))
    ax.set_xlabel("    ".join(dict.fromkeys(targets)), fontsize=9, labelpad=10)
    if label_rows is None:
        ax.set_yticks(range(mat.shape[0]))
        ax.set_yticklabels(mat.index, fontstyle="italic", fontsize=9)
        if row_colors is not None:
            for tick, color in zip(ax.get_yticklabels(), row_colors):
                tick.set_color(color)
    else:
        ax.set_yticks([])
        rows = [i for i, g in enumerate(mat.index) if g in label_rows]
        ax.set_yticks(rows)
        ax.set_yticklabels([mat.index[i] for i in rows], fontstyle="italic", fontsize=8)
        ax.yaxis.tick_right()
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.tick_params(length=0)
    ax.set_title(title, fontsize=10)
    cbar = fig.colorbar(im, ax=ax, shrink=0.35, aspect=8, pad=0.12 if label_rows else 0.04)
    cbar.set_label("Log$_2$FC vs. control", fontsize=8)
    fig.tight_layout()
    save(fig, name)


def marker_heatmaps():
    genes = HEATMAP_STEM + HEATMAP_ENTERO
    for day in (5, 11):
        mat = log2fc_per_sgrna(load_cpm(day), genes)
        colors = [STEM if g in HEATMAP_STEM else ENTERO for g in mat.index]
        heatmap(mat, f"marker_heatmap_day{day}", f"Knockdown, {day} days", row_colors=colors)
        mat.to_csv(OUT / f"marker_heatmap_day{day}.csv", float_format="%.4f")


def wnt_target_heatmap_day11(wnt):
    mat = log2fc_per_sgrna(load_cpm(11), wnt)
    ctnnb1 = mat[[c for c in mat.columns if c.startswith("CTNNB1")]].mean(axis=1)
    mat = mat.loc[ctnnb1.sort_values().index]
    heatmap(mat, "WNT_target_heatmap_day11", "WNT target genes, 11 days",
            label_rows=HEATMAP_WNT_LABELS, figsize=(4.2, 5))
    mat.to_csv(OUT / "WNT_target_heatmap_day11.csv", float_format="%.4f")


# ---------------------------------------------------------------------------

def main():
    OUT.mkdir(exist_ok=True)
    wnt = c2bbe1_wnt_target_set()
    print(f"C2BBe1 WNT target set: {len(wnt)} genes")

    ube2z_d9 = load_de("DE_UBE2Z_KD_day9")
    enrichment = wnt_enrichment(ube2z_d9, wnt)
    enrichment.to_csv(OUT / "volcano_UBE2Z_KD_day9_WNT_enrichment.csv", index=False)
    print("WNT targets among UBE2Z KD (day 9) downregulated genes:")
    print(enrichment.to_string(index=False))

    wnt_colors = {g: WNT_RED for g in wnt}
    markers = {**{g: STEM for g in STEM_MARKERS}, **{g: ENTERO for g in ENTERO_MARKERS}}
    volcano(ube2z_d9, "UBE2Z", wnt_colors, WNT_LABELS, "volcano_UBE2Z_KD_day9_WNT")
    volcano(ube2z_d9, "UBE2Z", markers, list(markers), "volcano_UBE2Z_KD_day9_markers")
    volcano(load_de("DE_CTNNB1_KD_day5"), "CTNNB1", wnt_colors, WNT_LABELS,
            "volcano_CTNNB1_KD_day5_WNT")
    volcano(load_de("DE_UBA6_KD_day16"), "UBA6", wnt_colors, WNT_LABELS,
            "volcano_UBA6_KD_day16_WNT")

    corr = ube2z_vs_ctnnb1_day5()
    corr.to_csv(OUT / "UBE2Z_vs_CTNNB1_KD_day5_correlation.csv", index=False)
    print(f"\nUBE2Z vs CTNNB1 (sgRNA 2) KD, day 5: r = {corr.pearson_r[0]:.3f} "
          f"({corr.genes[0]} genes)")

    gsea_hallmark_ube2z_day9()
    knockdown_cpm_day5()
    marker_heatmaps()
    wnt_target_heatmap_day11(wnt)


if __name__ == "__main__":
    main()
