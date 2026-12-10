"""
Western blot quantification for one blot (one protein, one exposure).

This workflow was run separately for each blot in the paper:
    SPOP   data_exported_from_fiji/SPOP_upon_SPOP_KD.csv    (Fig. 3H)
    NANOG  data_exported_from_fiji/NANOG_upon_SPOP_KD.csv   (Fig. 3I; 5-minute exposure)

Experiment
----------
Control and SPOP CRISPRi knockdown (KD) cells were collected as hPSCs and as
ectoderm (6 h), in three biological replicates (12 lanes):

    lanes 1-3    Control hPSC
    lanes 4-6    SPOP KD hPSC
    lanes 7-9    Control Ectoderm
    lanes 10-12  SPOP KD Ectoderm

Each blot was probed for the target protein and for vinculin (loading control).

Input: Fiji (ImageJ) measurements
---------------------------------
A fixed-size rectangle was measured over every band and over a band-free
background region in the same lane (Analyze > Measure: Area, Mean, IntDen).
The exported table has 48 rows, in four blocks of 12 lanes:

    rows  1-12   target bands
    rows 13-24   target background
    rows 25-36   vinculin bands
    rows 37-48   vinculin background

Steps
-----
1. Background correction per lane:  IntDen_band - Mean_background x Area_band
2. Loading normalization per lane:  target / vinculin
3. Scale to the mean of Control hPSC (= 1).
4. Statistics: two-way ANOVA (genotype x cell state), then Control vs SPOP KD
   within each cell state, Bonferroni-corrected for the two comparisons
   (as in GraphPad Prism). Two-sided; n = 3 biological replicates.
5. Plot: mean +/- SD with individual replicates.

Outputs (written to output/<protein>_*):
    _prism_table.csv   relative levels in Prism grouped-table layout
    _lane_values.csv   per-lane values at every step
    _stats.csv         ANOVA table and Bonferroni-corrected comparisons
    _quantification.png / .pdf

Usage
-----
    python western_blot_quantification.py data_exported_from_fiji/SPOP_upon_SPOP_KD.csv --protein SPOP
    python western_blot_quantification.py data_exported_from_fiji/NANOG_upon_SPOP_KD.csv --protein NANOG

Requires: pandas, numpy, scipy, statsmodels, matplotlib, seaborn.
Source notebook: 260116_WB_quant/SPOP_KD_WB_quantification.ipynb
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import statsmodels.api as sm
import statsmodels.formula.api as smf
from scipy import stats

N_LANES = 12
GENOTYPES = ["Control", "SPOP KD"]
STATES = ["hPSC", "Ectoderm (6 h)"]
LANE_LAYOUT = [(g, s) for s in STATES for g in GENOTYPES for _ in range(3)]
COLORS = {"Control": "#696A6A", "SPOP KD": "#325E9E"}


def stars(p: float) -> str:
    for cutoff, label in [(1e-4, "****"), (1e-3, "***"), (1e-2, "**"), (0.05, "*")]:
        if p < cutoff:
            return label
    return "ns"


def quantify(csv_path: Path) -> pd.DataFrame:
    """Per-lane background-corrected, vinculin-normalized, Control-hPSC-scaled values."""
    df = pd.read_csv(csv_path)
    if len(df) != 4 * N_LANES:
        raise ValueError(f"{csv_path.name}: expected {4 * N_LANES} rows, found {len(df)}")
    target, target_bg, vinc, vinc_bg = (df.iloc[i * N_LANES:(i + 1) * N_LANES] for i in range(4))

    def corrected(bands, background):
        return bands["IntDen"].to_numpy() - background["Mean"].to_numpy() * bands["Area"].to_numpy()

    lanes = pd.DataFrame({
        "lane": np.arange(1, N_LANES + 1),
        "genotype": [g for g, _ in LANE_LAYOUT],
        "cell_state": [s for _, s in LANE_LAYOUT],
        "target_corrected": corrected(target, target_bg),
        "vinculin_corrected": corrected(vinc, vinc_bg),
    })
    lanes["replicate"] = lanes.groupby(["genotype", "cell_state"]).cumcount() + 1
    lanes["target_over_vinculin"] = lanes["target_corrected"] / lanes["vinculin_corrected"]
    ref = lanes.loc[(lanes["genotype"] == "Control") & (lanes["cell_state"] == "hPSC"),
                    "target_over_vinculin"].mean()
    lanes["relative_level"] = lanes["target_over_vinculin"] / ref
    return lanes


def prism_table(lanes: pd.DataFrame) -> pd.DataFrame:
    """Rows: cell state. Columns: Control rep1-3, SPOP KD rep1-3."""
    t = lanes.pivot(index="cell_state", columns=["genotype", "replicate"], values="relative_level")
    t = t.reindex(index=STATES, columns=[(g, r) for g in GENOTYPES for r in (1, 2, 3)])
    t.columns = [f"{g} rep{r}" for g, r in t.columns]
    t.index.name = "Cell state"
    return t.round(4)


def two_way_anova_bonferroni(lanes: pd.DataFrame) -> pd.DataFrame:
    """Two-way ANOVA, then Control vs KD in each cell state using the pooled
    residual variance, Bonferroni-corrected (GraphPad Prism's method)."""
    d = lanes.rename(columns={"relative_level": "y"})
    fit = smf.ols("y ~ C(genotype) * C(cell_state)", data=d).fit()

    anova = sm.stats.anova_lm(fit, typ=2).reset_index().rename(columns={"index": "term"})
    anova = anova.rename(columns={"PR(>F)": "p_value", "df": "df"})
    anova.insert(0, "section", "two-way ANOVA")

    rows = []
    for state in STATES:
        ctrl = d.loc[(d.genotype == "Control") & (d.cell_state == state), "y"]
        kd = d.loc[(d.genotype == "SPOP KD") & (d.cell_state == state), "y"]
        diff = ctrl.mean() - kd.mean()
        se = np.sqrt(fit.mse_resid * (1 / len(ctrl) + 1 / len(kd)))
        t_stat = diff / se
        p_raw = 2 * stats.t.sf(abs(t_stat), fit.df_resid)
        p_adj = min(1.0, p_raw * len(STATES))
        rows.append({
            "section": "Bonferroni comparison",
            "term": f"Control vs SPOP KD, {state}",
            "mean_difference": diff, "t": t_stat, "df": fit.df_resid,
            "p_value": p_adj, "significance": stars(p_adj),
        })
    return pd.concat([anova, pd.DataFrame(rows)], ignore_index=True)


def plot(lanes: pd.DataFrame, protein: str, comparisons: pd.DataFrame, out_stem: Path) -> None:
    plt.rcParams.update({"font.family": "Arial", "pdf.fonttype": 42, "ps.fonttype": 42})
    sns.set_style("white")
    fig, ax = plt.subplots(figsize=(2.6, 3.4))

    sns.barplot(data=lanes, x="cell_state", y="relative_level", hue="genotype",
                order=STATES, hue_order=GENOTYPES, palette=COLORS, errorbar="sd",
                capsize=0.15, err_kws={"linewidth": 1, "color": "black"},
                edgecolor="black", linewidth=1, ax=ax)
    sns.stripplot(data=lanes, x="cell_state", y="relative_level", hue="genotype",
                  order=STATES, hue_order=GENOTYPES, dodge=True, palette={g: "black" for g in GENOTYPES},
                  size=4, jitter=0.08, legend=False, ax=ax)

    top = lanes.groupby(["genotype", "cell_state"])["relative_level"].max().max()
    for i, state in enumerate(STATES):
        label = comparisons.loc[comparisons["term"].str.endswith(state), "significance"].iloc[0]
        y = top * 1.08
        ax.plot([i - 0.2, i + 0.2], [y, y], color="black", linewidth=1)
        ax.text(i, y, label, ha="center", va="bottom", fontsize=10)

    ax.set_ylim(0, top * 1.25)
    ax.set_xlabel("")
    ax.set_ylabel(f"Relative {protein} protein level")
    ax.set_title(f"{protein} Protein")
    ax.legend(title=None, frameon=False, loc="upper center", bbox_to_anchor=(0.5, 1.22), ncol=2)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(out_stem.parent / f"{out_stem.name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    parser.add_argument("csv", type=Path, help="Fiji measurement table for one blot")
    parser.add_argument("--protein", required=True, help="Target protein name, e.g. SPOP or NANOG")
    parser.add_argument("--outdir", type=Path, default=Path(__file__).resolve().parent / "output")
    args = parser.parse_args()

    args.outdir.mkdir(exist_ok=True)
    prefix = args.outdir / args.protein

    lanes = quantify(args.csv)
    table = prism_table(lanes)
    results = two_way_anova_bonferroni(lanes)
    comparisons = results[results["section"] == "Bonferroni comparison"]

    lanes.to_csv(f"{prefix}_lane_values.csv", index=False)
    table.to_csv(f"{prefix}_prism_table.csv")
    results.to_csv(f"{prefix}_stats.csv", index=False)
    plot(lanes, args.protein, comparisons, Path(f"{prefix}_quantification"))

    print(f"{args.protein}: relative protein level (Control hPSC = 1)\n{table.to_string()}\n")
    print(comparisons[["term", "mean_difference", "p_value", "significance"]].to_string(index=False))


if __name__ == "__main__":
    main()
