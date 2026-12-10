"""
GFP-SMAD4 co-immunoprecipitation mass spectrometry.

Endogenously GFP-tagged SMAD4 was pulled down with a GFP nanobody from RUES2
GFP-SMAD4 knock-in cells as hPSCs, ectoderm (24 h) and primitive streak (24 h),
and from GFP-only control cells in ectoderm (24 h); n = 3 biological replicates
each. Eluates were labelled with TMTpro and quantified in one multiplex.

Inputs (data_TMT_relative_abundance/)
    GFP-SMAD4_pulldown_with_GFP_control.csv
        All 12 channels: P_1-3 (hPSC), Ecto_1-3 (ectoderm), MPS_1-3 (primitive
        streak), Ecto_con_1-3 (GFP-only control, ectoderm). Per-protein relative
        abundance (%; each row sums to 100). Channels are not normalized to each
        other (normalization factors = 1), so that enrichment over the GFP-only
        control is preserved.
    GFP-SMAD4_pulldown_by_cell_state.csv
        The 9 GFP-SMAD4 channels only, with channel normalization applied.
        Per-protein relative abundance (%; each row sums to 100).

Analyses
    SMAD4_interactors_ectoderm
        GFP-SMAD4 vs GFP-only in ectoderm. Per protein: log2 fold change of the mean
        log2 abundance, and a two-sided Welch's t-test on log2 values (n = 3 vs 3).
        The input tables contain abundances only; the p-values are computed here.
        Volcano plot with SMAD4, SKI and SKIL highlighted; all proteins in a table.
    SKI_SKIL_abundance_by_cell_state
        Mean relative abundance (%) of SKI and SKIL in GFP-SMAD4 pulldowns from
        hPSCs, ectoderm and primitive streak (heatmap).

Outputs (output/)
    SMAD4_interactors_ectoderm.csv / .pdf / .png
    SKI_SKIL_abundance_by_cell_state.csv / .pdf / .png

Usage
    python SMAD4_co-IP_mass_spec.py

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
DATA = HERE / "data_TMT_relative_abundance"
OUT = HERE / "output"

CHANNELS = {
    "hPSC": ["P_1", "P_2", "P_3"],
    "Ectoderm": ["Ecto_1", "Ecto_2", "Ecto_3"],
    "Primitive streak": ["MPS_1", "MPS_2", "MPS_3"],
    "GFP control (ectoderm)": ["Ecto_con_1", "Ecto_con_2", "Ecto_con_3"],
}
HIGHLIGHT = ["SMAD4", "SKI", "SKIL"]
PURPLE = "#814198"
P_COL = "p_value_two_sided_Welch_t_test_log2"

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
})


def load(name):
    df = pd.read_csv(DATA / name)
    df = df[df["UniprotID"] != "**NORMALIZATION_FACTORS**"]
    return df.set_index("GeneSymbol")


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def smad4_interactors_ectoderm():
    df = load("GFP-SMAD4_pulldown_with_GFP_control.csv")
    smad4 = df[CHANNELS["Ectoderm"]].astype(float)
    control = df[CHANNELS["GFP control (ectoderm)"]].astype(float)

    # half the smallest positive value, so that log2 is defined for every channel
    pseudocount = 0.5 * pd.concat([smad4, control], axis=1).where(lambda x: x > 0).min().min()
    a, b = np.log2(smad4 + pseudocount), np.log2(control + pseudocount)
    # two-sided Welch's t-test (unequal variances) on log2 values, 3 vs 3 replicates, unadjusted
    p = stats.ttest_ind(a, b, axis=1, equal_var=False).pvalue

    res = pd.DataFrame({
        "UniprotID": df["UniprotID"],
        "Description": df["Description"],
        "Peptides": df["Peptides"],
        "log2FC_GFP-SMAD4_vs_GFP": a.mean(axis=1) - b.mean(axis=1),
        P_COL: p,
    }, index=df.index)
    res["neg_log10_p"] = -np.log10(res[P_COL])
    res = res.sort_values("log2FC_GFP-SMAD4_vs_GFP", ascending=False)
    res.to_csv(OUT / "SMAD4_interactors_ectoderm.csv")

    fig, ax = plt.subplots(figsize=(3.2, 3.0))
    hl = res.index.isin(HIGHLIGHT)
    ax.scatter(res.loc[~hl, "log2FC_GFP-SMAD4_vs_GFP"], res.loc[~hl, "neg_log10_p"],
               s=10, color="0.75", alpha=0.6, edgecolor="none")
    ax.scatter(res.loc[hl, "log2FC_GFP-SMAD4_vs_GFP"], res.loc[hl, "neg_log10_p"],
               s=14, color=PURPLE, edgecolor="none", zorder=3)
    offsets = {"SMAD4": (-4, 2, "right", "bottom"), "SKI": (-4, -2, "right", "top"),
               "SKIL": (4, 0, "left", "center")}
    for gene in HIGHLIGHT:
        dx, dy, ha, va = offsets[gene]
        ax.annotate(gene, (res.at[gene, "log2FC_GFP-SMAD4_vs_GFP"], res.at[gene, "neg_log10_p"]),
                    xytext=(dx, dy), textcoords="offset points", ha=ha, va=va, fontsize=9)

    ax.set_ylim(bottom=0)
    ax.set_xlabel(r"Log$_2$(GFP-SMAD4 / GFP Control)")
    ax.set_ylabel(r"$-$Log$_{10}$(p-value)")
    ax.set_title("SMAD4 interactors in ectoderm (24 h)", fontsize=10)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    save(fig, "SMAD4_interactors_ectoderm")
    return res


def ski_skil_abundance_by_cell_state():
    df = load("GFP-SMAD4_pulldown_by_cell_state.csv")
    states = ["hPSC", "Ectoderm", "Primitive streak"]
    mean = pd.DataFrame({s: df.loc[["SKI", "SKIL"], CHANNELS[s]].astype(float).mean(axis=1)
                         for s in states})
    mean.to_csv(OUT / "SKI_SKIL_abundance_by_cell_state.csv", float_format="%.2f")

    fig, ax = plt.subplots(figsize=(2.6, 1.8))
    sns.heatmap(mean, cmap="Reds", linewidths=0, ax=ax,
                cbar_kws={"shrink": 0.75, "label": "Relative\nabundance (%)"})
    ax.set_xlabel("")
    ax.set_ylabel("")
    ax.set_xticklabels(["hPSC", "Ectoderm", "Primitive\nstreak"], rotation=90)
    ax.set_yticklabels(ax.get_yticklabels(), rotation=0)
    ax.set_title("GFP-SMAD4 pulldown", fontsize=10)
    fig.tight_layout()
    save(fig, "SKI_SKIL_abundance_by_cell_state")
    return mean


def main():
    OUT.mkdir(exist_ok=True)
    res = smad4_interactors_ectoderm()
    print(f"GFP-SMAD4 vs GFP-only, ectoderm: {len(res)} proteins")
    print(res.loc[HIGHLIGHT, ["log2FC_GFP-SMAD4_vs_GFP", P_COL]]
          .to_string(float_format="{:.3g}".format))
    print("\nTop 10 by log2 fold change:", ", ".join(res.index[:10].astype(str)))
    print("\nSKI and SKIL relative abundance (%) in GFP-SMAD4 pulldowns")
    print(ski_skil_abundance_by_cell_state().round(1).to_string())


if __name__ == "__main__":
    main()
