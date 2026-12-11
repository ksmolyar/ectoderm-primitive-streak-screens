"""
Bulk RNA-seq of E-CADHERIN (CDH1) and P-CADHERIN (CDH3) CRISPRi knockdown at 24 h of
primitive streak differentiation, in UBE2Z-/- and in UBE2Z+/+ CRISPRi hPSCs
(n = 3 independent differentiations per condition). Sequenced by Plasmidsaurus.

Input
    data/CPM_cadherin_rescue.csv   counts per million for the genes plotted. Columns:
        Control                    UBE2Z+/+, control sgRNA
        UBE2Z-KO                   UBE2Z-/-, control sgRNA
        UBE2Z-KO_CDH1-KD, UBE2Z-KO_CDH3-KD   UBE2Z-/-, CDH1 or CDH3 sgRNA
        CDH1-KD, CDH3-KD           UBE2Z+/+, CDH1 or CDH3 sgRNA

Values are plotted relative to the mean of Control (fold change, or log2 fold change);
mean +/- SD. Statistics: two-sided Welch's t-test on CPM for planned comparisons,
Holm-Sidak-corrected within each gene.

Analyses (output/)
    WNT_targets_UBE2Z-KO_cadherin_KD   TBXT, DKK1, NKD1: Control vs UBE2Z-/-, and UBE2Z-/- vs
                                       UBE2Z-/- with CDH1 or CDH3 knockdown (3 comparisons)
    cadherin_knockdown_UBE2Z-WT        CDH1 and CDH3 mRNA, Control vs its own knockdown
    WNT_targets_UBE2Z-WT_cadherin_KD   TBXT, SP5, DKK1, NKD1: Control vs CDH1 or CDH3
                                       knockdown in UBE2Z+/+ cells (2 comparisons)
    cadherin_rescue_stats.csv          every comparison

Usage
    python cadherin_rescue.py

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

HERE = Path(__file__).resolve().parent
DATA = HERE / "data" / "CPM_cadherin_rescue.csv"
OUT = HERE / "output"

COLORS = {"Control": "#BFBFBF", "UBE2Z-KO": "#8C1D18", "UBE2Z-KO_CDH1-KD": "#AF615D",
          "UBE2Z-KO_CDH3-KD": "#CB9997", "CDH1-KD": "#3D6785", "CDH3-KD": "#8FAEC2"}
LABELS = {"Control": "Control", "UBE2Z-KO": "Control", "UBE2Z-KO_CDH1-KD": "E-CADHERIN",
          "UBE2Z-KO_CDH3-KD": "P-CADHERIN", "CDH1-KD": "E-CADHERIN", "CDH3-KD": "P-CADHERIN"}
RESCUE = dict(
    groups=["Control", "UBE2Z-KO", "UBE2Z-KO_CDH1-KD", "UBE2Z-KO_CDH3-KD"],
    comparisons=[("Control", "UBE2Z-KO"), ("UBE2Z-KO", "UBE2Z-KO_CDH1-KD"),
                 ("UBE2Z-KO", "UBE2Z-KO_CDH3-KD")],
    genes=["TBXT", "DKK1", "NKD1"])
WT_BACKGROUND = dict(
    groups=["Control", "CDH1-KD", "CDH3-KD"],
    comparisons=[("Control", "CDH1-KD"), ("Control", "CDH3-KD")],
    genes=["TBXT", "SP5", "DKK1", "NKD1"])

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "mathtext.fontset": "custom", "mathtext.rm": "Arial", "mathtext.bf": "Arial:italic",
})


def italic(gene):
    return r"$\mathbf{" + gene + "}$"


def stars(p):
    return "***" if p < 0.001 else "**" if p < 0.01 else "*" if p < 0.05 else "ns"


def holm_sidak(p):
    p = np.asarray(p, float)
    adj, running = np.empty(len(p)), 0.0
    for rank, i in enumerate(np.argsort(p)):
        running = max(running, 1 - (1 - p[i]) ** (len(p) - rank))
        adj[i] = running
    return adj


def load():
    cpm = pd.read_csv(DATA).drop(columns="gene_id").set_index("gene_name")
    group = pd.Series({c: c.rsplit("_rep", 1)[0] for c in cpm.columns})
    return cpm, group


def test(cpm, group, gene, comparisons):
    v = {g: cpm.loc[gene, group.index[group == g]].to_numpy(float) for g in set(group)}
    p = [stats.ttest_ind(v[a], v[b], equal_var=False).pvalue for a, b in comparisons]
    return [dict(gene=gene, group_a=a, group_b=b, p_Welch=pr, p_Holm_Sidak=pa,
                 significance=stars(pa)) for (a, b), pr, pa in zip(comparisons, p, holm_sidak(p))]


def bars(ax, cpm, group, gene, groups, tests, log2):
    ctrl = cpm.loc[gene, group.index[group == "Control"]].mean()
    vals = {g: cpm.loc[gene, group.index[group == g]].to_numpy(float) / ctrl for g in groups}
    if log2:
        vals = {g: np.log2(v) for g, v in vals.items()}
    rng = np.random.default_rng(0)
    for i, g in enumerate(groups):
        v = vals[g]
        ax.bar(i, v.mean(), yerr=v.std(ddof=1), color=COLORS[g], edgecolor="black", lw=0.8,
               width=0.55, capsize=3, zorder=2)
        ax.scatter(i + rng.uniform(-0.12, 0.12, len(v)), v, s=12, c="black", zorder=3)
    top = max(max(v.max(), 0) for v in vals.values())
    span = max(max(v.max(), 0) - min(v.min(), 0) for v in vals.values())
    for k, t in enumerate(tests):
        x0, x1 = groups.index(t["group_a"]), groups.index(t["group_b"])
        y = top + span * (0.12 + 0.14 * k)
        ax.plot([x0 + 0.1, x1 - 0.1], [y, y], color="black", lw=0.8)
        ax.text((x0 + x1) / 2, y, t["significance"], ha="center", va="bottom", fontsize=8)
    if log2:
        ax.axhline(0, color="black", lw=0.8)
    ax.set_xticks(range(len(groups)))
    in_ko_panel = any("UBE2Z-KO" in g for g in groups)
    genotype = lambda g: (" (−/−)" if "UBE2Z-KO" in g else " (+/+)") if in_ko_panel else ""
    ax.set_xticklabels([LABELS[g] + genotype(g) for g in groups], rotation=90, fontsize=8)
    ax.set_title(italic(gene), fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)


def panel(cpm, group, cfg, name, log2=True, ylabel=None):
    rows = []
    fig, axes = plt.subplots(1, len(cfg["genes"]), figsize=(1.6 * len(cfg["genes"]) + 0.6, 3.4))
    for i, (ax, gene) in enumerate(zip(np.atleast_1d(axes), cfg["genes"])):
        tests = test(cpm, group, gene, cfg["comparisons"])
        rows += tests
        shown = cfg.get("shown", {}).get(gene, cfg["groups"])
        bars(ax, cpm, group, gene, shown,
             [t for t in tests if t["group_a"] in shown and t["group_b"] in shown], log2)
        if i == 0:
            ax.set_ylabel(ylabel)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)
    return rows


def main():
    OUT.mkdir(exist_ok=True)
    cpm, group = load()
    log2_label = "Log$_2$ fold change vs.\ncontrol primitive streak"
    rows = panel(cpm, group, RESCUE, "WNT_targets_UBE2Z-KO_cadherin_KD", ylabel=log2_label)
    # knockdown check: both comparisons tested together per gene; each panel shows its own KD
    kd_cfg = dict(WT_BACKGROUND, genes=["CDH1", "CDH3"],
                  shown={"CDH1": ["Control", "CDH1-KD"], "CDH3": ["Control", "CDH3-KD"]})
    rows += panel(cpm, group, kd_cfg, "cadherin_knockdown_UBE2Z-WT", log2=False,
                  ylabel="Fold change vs. control")
    rows += panel(cpm, group, WT_BACKGROUND, "WNT_targets_UBE2Z-WT_cadherin_KD",
                  ylabel=log2_label)
    table = pd.DataFrame(rows)
    table.to_csv(OUT / "cadherin_rescue_stats.csv", index=False, float_format="%.4g")
    print(table.to_string(index=False))


if __name__ == "__main__":
    main()
