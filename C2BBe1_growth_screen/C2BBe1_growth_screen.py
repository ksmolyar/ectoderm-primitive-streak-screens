"""
Arrayed CRISPRi growth assay in C2BBe1 colorectal carcinoma cells.

CRISPRi C2BBe1 cells were transduced with GFP-expressing sgRNA vectors (two
non-targeting controls, and two sgRNAs each against CTNNB1, UBE2Z and UBA6) at
low MOI, so that each well contains sgRNA+ (GFP+) and untransduced (GFP-) cells.
Cells were transduced on 2026-04-03 (day 0). The fraction of GFP+ cells was measured by
flow cytometry (FlowJo gate scatter/singlets/BL1+) on day 3 (baseline) and at each
passage thereafter.
Knockdowns that slow growth lose GFP+ cells over time.

Input (data_flow_cytometry/)
    growth_CTNNB1_UBE2Z_UBA6_pct_GFP.csv
        %GFP+ per well: date, days_after_transduction, target, sgRNA_number, sgRNA_code, replicate,
        pct_GFP, and the FlowJo export file and well it came from.

Calculation
    1. For each replicate well: log2(%GFP+ on day n / %GFP+ of the same replicate at the
       baseline, the first measurement, day 3).
    2. Subtract, for each day, the mean of all control-sgRNA wells.
    3. Plot mean +/- SD across replicate wells per sgRNA.

Outputs (output/)
    growth_relative_sgRNA_abundance.csv   per-well and per-sgRNA (mean, SD, n) values
    growth_relative_sgRNA_abundance.pdf / .png

Usage
    python C2BBe1_growth_screen.py

Requires: pandas, numpy, matplotlib.
"""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
DATA = HERE / "data_flow_cytometry" / "growth_CTNNB1_UBE2Z_UBA6_pct_GFP.csv"
OUT = HERE / "output"

STYLE = {  # (target, sgRNA number): (color, marker)
    ("Control", 1): ("#7A7A7A", "o"), ("Control", 2): ("#A6A6A6", "s"),
    ("UBE2Z", 1): ("#A8241F", "v"), ("UBE2Z", 2): ("#7E1F1F", "o"),
    ("UBA6", 1): ("#C766A8", "D"), ("UBA6", 2): ("#B5679A", "o"),
    ("CTNNB1", 1): ("#262A6B", "o"), ("CTNNB1", 2): ("#2E3480", "v"),
}

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42,
    "mathtext.fontset": "custom", "mathtext.rm": "Arial",
    "mathtext.bf": "Arial:italic",
})


def relative_abundance(df):
    wide = df.pivot_table(index=["target", "sgRNA_number", "replicate"],
                          columns="days_after_transduction", values="pct_GFP")
    baseline = wide.columns.min()
    l2 = np.log2(wide.div(wide[baseline], axis=0))
    control_mean = l2.xs("Control", level="target").mean()
    rel = (l2 - control_mean).stack().rename("log2FC_vs_control").reset_index()
    rel = rel.rename(columns={"days_after_transduction": "day"})
    summary = (rel.groupby(["target", "sgRNA_number", "day"])["log2FC_vs_control"]
               .agg(mean="mean", sd="std", n="size").reset_index())
    return rel, summary


def plot(summary):
    fig, ax = plt.subplots(figsize=(4.6, 3.2))
    for (target, sg), (color, marker) in STYLE.items():
        s = summary[(summary["target"] == target) & (summary["sgRNA_number"] == sg)]
        if s.empty:
            continue
        name = f"control {sg}" if target == "Control" else rf"$\mathbf{{{target}}}$ #{sg}"
        ax.errorbar(s["day"], s["mean"], yerr=s["sd"], color=color, marker=marker, ms=5,
                    lw=1.5, capsize=3, label=name)
    days = sorted(summary["day"].unique())
    ax.set_xticks(days)
    ax.set_xlim(0, max(days) + 1)
    ax.set_xlabel("Days after transduction")
    ax.set_ylabel("Relative sgRNA abundance\n" + r"(log$_2$FC vs. control)")
    ax.set_title("Knockdown growth effect")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, bbox_to_anchor=(1.02, 1), loc="upper left", fontsize=9)
    fig.tight_layout()
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"growth_relative_sgRNA_abundance.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    OUT.mkdir(exist_ok=True)
    df = pd.read_csv(DATA)
    rel, summary = relative_abundance(df)
    table = rel.merge(summary, on=["target", "sgRNA_number", "day"])
    table.to_csv(OUT / "growth_relative_sgRNA_abundance.csv", index=False, float_format="%.4f")
    plot(summary)
    last = summary[summary["day"] == summary["day"].max()]
    print(f"Day {summary['day'].max()}, log2FC vs control (mean +/- SD, n):")
    print(last.round(2).to_string(index=False))


if __name__ == "__main__":
    main()
