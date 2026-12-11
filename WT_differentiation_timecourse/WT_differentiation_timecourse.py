"""
Single-cell RNA-seq time course of unperturbed H1 hPSC differentiation (10x Genomics
3' CellPlex). Wild-type hPSCs and cells at 6, 12, 18 and 24 h of primitive streak or
ectoderm differentiation were labelled with one Cell Multiplexing Oligo each, pooled and
run in two lanes. Reads were processed with Cell Ranger multi v9.0.1 (GRCh38-2024-A).

Input (not in this repository; download from GEO)
    --h5-dir   folder with the 18 per-sample Cell Ranger outputs,
               sample_filtered_feature_bc_matrix_<sample>_<lane>.h5
               (<sample> = hPSC, Ecto6/12/18/24, MPS6/12/18/24; <lane> = 1, 2)
    --gep-spectra  cNMF gene spectra from the Perturb-seq screen (table S2), genes x programs

Processing
    1. Combine samples; remove cells with < 8,000 UMIs.
    2. Normalize to 10,000 counts per cell and log-transform (log1p, natural log).
    3. Remove cells in the lowest 1% of GAPDH expression.
    4. UMAP: 3,000 highly variable genes (Scanpy, seurat flavor), scaled, 50 PCs computed,
       neighbors k = 50 on 40 PCs, UMAP min_dist 0.8, spread 1.2.
    5. Gene expression programs: usage of each table S2 program per cell, estimated with
       starCAT against the linear-scale normalized expression of all genes (negative
       spectra values set to 0; usage normalized to sum to 1 per cell).
    6. Pseudobulk per sample: (sum of UMIs for the gene + 0.5) / (sum of all UMIs) x 10,000;
       log2 fold change vs hPSC; 95% interval from 1,000 bootstrap resamplings of cells.

Outputs (output/)
    cell_counts                      cells per sample after each filter
    UMAP_timecourse                  UMAP coloured by sample
    GEP_usage_timecourse             usage of the five lineage programs per sample (violins;
                                     dashed line, hPSC median)
    hPSC_expression_TGFb_targets     SKIL, NANOG, PMEPA1, BAMBI in hPSCs
    hPSC_expression_UBE2Z_cascade    UBA6, UBE2Z, UBR1-3, CAPN15, UBD in hPSCs
    pseudobulk_ectoderm_TGFb_targets PMEPA1, BAMBI, SKIL, NANOG over ectoderm induction
    pseudobulk_streak_UBE2Z_cascade  UBA6, UBE2Z, UBR1-3, CAPN15 (+ TBXT, MIXL1, SOX2) over
                                     primitive streak induction
    Per-cell values (UMAP coordinates, program usage) and pseudobulk tables as CSV.

Usage
    python WT_differentiation_timecourse.py --h5-dir <GEO download folder> \
        --gep-spectra ../supplementary_data/<table S2 gene spectra>.csv

Requires: scanpy, anndata, numpy, pandas, scipy, matplotlib, seaborn, starcatpy.
"""

import argparse
import tempfile
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import seaborn as sns

HERE = Path(__file__).resolve().parent
OUT = HERE / "output"

MIN_UMI = 8000
GAPDH_QUANTILE = 0.01
SAMPLES = ["hPSC", "Ecto6", "Ecto12", "Ecto18", "Ecto24", "MPS6", "MPS12", "MPS18", "MPS24"]
COLORS = {"hPSC": "#AEADAD",
          "MPS6": "#E8C9C2", "MPS12": "#EA9D8B", "MPS18": "#EA6143", "MPS24": "#932810",
          "Ecto6": "#B7C8E1", "Ecto12": "#68A2F3", "Ecto18": "#136DEC", "Ecto24": "#09326D"}
LABELS = {"hPSC": "hPSC",
          **{f"Ecto{h}": f"Ectoderm {h} h" for h in (6, 12, 18, 24)},
          **{f"MPS{h}": f"Primitive streak {h} h" for h in (6, 12, 18, 24)}}
LINEAGE_PROGRAMS = ["Primitive streak 1 (NODAL)", "Primitive streak 2 (TBX6)",
                    "Primitive streak 3 (FGF8)", "Ectoderm (Anterior)", "Ectoderm (Neural)"]
TGFB_TARGETS = ["PMEPA1", "BAMBI", "SKIL", "NANOG"]
CASCADE = ["UBA6", "UBE2Z", "UBR1", "UBR2", "UBR3", "CAPN15", "UBD"]
STREAK_REFERENCE = ["TBXT", "MIXL1", "SOX2"]
N_BOOT = 1000

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "pdf.fonttype": 42, "ps.fonttype": 42,
})


def save(fig, name):
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


# ---------------------------------------------------------------------------
# Loading and filtering
# ---------------------------------------------------------------------------

def load(h5_dir):
    parts = []
    for path in sorted(Path(h5_dir).glob("sample_filtered_feature_bc_matrix_*.h5")):
        sample, lane = path.stem.replace("sample_filtered_feature_bc_matrix_", "").rsplit("_", 1)
        a = sc.read_10x_h5(path)
        a.var_names_make_unique()
        a.obs["sample"], a.obs["lane"] = sample, lane
        a.obs_names = [f"{bc}-{sample}-L{lane}" for bc in a.obs_names]
        parts.append(a)
    if len(parts) != 18:
        raise FileNotFoundError(f"expected 18 per-sample .h5 files in {h5_dir}, found {len(parts)}")
    adata = ad.concat(parts, join="outer")
    adata.obs["sample"] = pd.Categorical(adata.obs["sample"], categories=SAMPLES)
    adata.obs["n_umi"] = np.asarray(adata.X.sum(axis=1)).ravel()
    return adata


def filter_and_normalize(adata):
    counts = {"combined": adata.obs["sample"].value_counts()}
    adata = adata[adata.obs["n_umi"] >= MIN_UMI].copy()
    counts[f"UMI >= {MIN_UMI}"] = adata.obs["sample"].value_counts()
    adata.layers["counts"] = adata.X.copy()
    sc.pp.normalize_total(adata, target_sum=1e4)
    sc.pp.log1p(adata)
    gapdh = np.asarray(adata[:, "GAPDH"].X.todense()).ravel()
    adata = adata[gapdh >= np.quantile(gapdh, GAPDH_QUANTILE)].copy()
    counts["GAPDH filter"] = adata.obs["sample"].value_counts()
    table = pd.DataFrame(counts).loc[SAMPLES]
    table.loc["total"] = table.sum()
    table.to_csv(OUT / "cell_counts.csv")
    return adata, table


# ---------------------------------------------------------------------------
# UMAP and gene expression programs
# ---------------------------------------------------------------------------

def umap(adata):
    hvg = adata.copy()
    sc.pp.highly_variable_genes(hvg, n_top_genes=3000, flavor="seurat")
    hvg = hvg[:, hvg.var["highly_variable"]].copy()
    sc.pp.scale(hvg, max_value=10)
    sc.tl.pca(hvg, svd_solver="arpack")
    sc.pp.neighbors(hvg, n_neighbors=50, n_pcs=40)
    sc.tl.umap(hvg, min_dist=0.8, spread=1.2)
    coords = pd.DataFrame(hvg.obsm["X_umap"], index=hvg.obs_names, columns=["UMAP1", "UMAP2"])
    coords["sample"] = hvg.obs["sample"].values
    coords.to_csv(OUT / "UMAP_timecourse.csv", float_format="%.4f")

    fig, ax = plt.subplots(figsize=(4.2, 3.4))
    for s in SAMPLES:
        c = coords[coords["sample"] == s]
        ax.scatter(c.UMAP1, c.UMAP2, s=2, c=COLORS[s], label=LABELS[s], linewidths=0,
                   rasterized=True)
    ax.set_axis_off()
    ax.legend(frameon=False, fontsize=7, markerscale=4, bbox_to_anchor=(1, 0.5), loc="center left")
    save(fig, "UMAP_timecourse")


def gep_usage(adata, spectra_path):
    from starcat import starCAT
    spectra = pd.read_csv(spectra_path, index_col=0).clip(lower=0)   # genes x programs
    query = adata.copy()
    query.X = query.X.copy()
    query.X.data = np.expm1(query.X.data)                            # linear normalized expression
    with tempfile.TemporaryDirectory() as tmp:
        ref = Path(tmp) / "reference.tsv"
        spectra.T.to_csv(ref, sep="\t")                               # starCAT: programs x genes
        usage, _ = starCAT(reference=str(ref)).fit_transform(query)
    usage.index = adata.obs_names
    usage.insert(0, "sample", adata.obs["sample"].values)
    usage.to_csv(OUT / "GEP_usage_timecourse.csv", float_format="%.5f")

    fig, axes = plt.subplots(1, len(LINEAGE_PROGRAMS), figsize=(11, 3.6), sharey=True)
    for ax, prog in zip(axes, LINEAGE_PROGRAMS):
        sns.violinplot(data=usage, y="sample", x=prog, order=SAMPLES, hue="sample",
                       palette=COLORS, cut=0, linewidth=0.6, inner=None, density_norm="width",
                       legend=False, ax=ax)
        medians = usage.groupby("sample", observed=True)[prog].median().reindex(SAMPLES)
        ax.scatter(medians.values, range(len(SAMPLES)), s=10, c="white", edgecolors="black",
                   linewidths=0.4, zorder=3)
        ax.axvline(usage.loc[usage["sample"] == "hPSC", prog].median(), color="grey",
                   lw=0.8, ls="--", zorder=0)
        ax.set_title(prog, fontsize=9)
        ax.set_xlabel("GEP usage")
        ax.set_ylabel("")
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_yticks(range(len(SAMPLES)))
    axes[0].set_yticklabels([LABELS[s] for s in SAMPLES], fontsize=8)
    fig.tight_layout()
    save(fig, "GEP_usage_timecourse")
    return usage


# ---------------------------------------------------------------------------
# Expression in hPSCs and pseudobulk time courses
# ---------------------------------------------------------------------------

def hpsc_expression(adata, genes, name, title):
    present = [g for g in genes if g in adata.var_names]
    hpsc = adata[adata.obs["sample"] == "hPSC"]
    df = pd.DataFrame(np.asarray(hpsc[:, present].X.todense()) / np.log(2), columns=present)
    summary = pd.DataFrame({"pct_cells_detected": (df > 0).mean() * 100,
                            "mean_log2_CP10k_plus_1": df.mean()})
    summary = summary.reindex(genes)                                 # absent genes: not detected
    summary.to_csv(OUT / f"{name}.csv", float_format="%.3f")

    fig, ax = plt.subplots(figsize=(0.55 * len(genes) + 0.8, 2.6))
    for i, g in enumerate(genes):
        if g in df and (df[g] > 0).any():
            vp = ax.violinplot(df[g], positions=[i], widths=0.8, showextrema=False)
            vp["bodies"][0].set_facecolor("#9E9E9E")
            vp["bodies"][0].set_edgecolor("black")
            vp["bodies"][0].set_linewidth(0.5)
        else:
            ax.text(i, 0.05, "n.d.", ha="center", va="bottom", fontsize=8)
    ax.set_xticks(range(len(genes)))
    ax.set_xticklabels(genes, rotation=70, ha="right", fontstyle="italic")
    ax.set_ylim(bottom=0)
    ax.set_ylabel(r"Expression, log$_2$(CP10k + 1)")
    ax.set_title(f"{title} (n = {hpsc.n_obs} cells)", fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    save(fig, name)


def pseudobulk(adata, genes, lineage, name, xlabel):
    present = [g for g in genes if g in adata.var_names]
    order = ["hPSC"] + [f"{lineage}{h}" for h in (6, 12, 18, 24)]
    hours = [0, 6, 12, 18, 24]
    counts = adata.layers["counts"]
    total = np.asarray(counts.sum(axis=1)).ravel()
    gene_counts = np.asarray(counts[:, [adata.var_names.get_loc(g) for g in present]].todense())
    idx = {s: np.where(adata.obs["sample"] == s)[0] for s in order}
    cells = np.concatenate(list(idx.values()))
    detected = gene_counts[cells].sum(axis=0) > 0
    not_detected = [g for g, d in zip(present, detected) if not d] + \
                   [g for g in genes if g not in present]
    if not_detected:
        print(f"{name}: not detected at any time point: {', '.join(not_detected)}")
    present = [g for g, d in zip(present, detected) if d]
    gene_counts = gene_counts[:, detected]

    def pb(cells):
        return (gene_counts[cells].sum(axis=0) + 0.5) / total[cells].sum() * 1e4

    rng = np.random.default_rng(0)
    boots = {s: np.array([pb(rng.choice(idx[s], len(idx[s]))) for _ in range(N_BOOT)]) for s in order}
    base = pb(idx["hPSC"])
    rows = []
    for s, h in zip(order, hours):
        fc = np.log2(boots[s] / boots["hPSC"])
        for j, g in enumerate(present):
            rows.append(dict(gene=g, sample=s, hours=h, n_cells=len(idx[s]),
                             log2FC_vs_hPSC=np.log2(pb(idx[s])[j] / base[j]),
                             ci_low=np.percentile(fc[:, j], 2.5),
                             ci_high=np.percentile(fc[:, j], 97.5),
                             pct_cells_detected=(gene_counts[idx[s], j] > 0).mean() * 100))
    table = pd.DataFrame(rows)
    table.to_csv(OUT / f"{name}.csv", index=False, float_format="%.4f")

    fig, ax = plt.subplots(figsize=(3.6, 3.0))
    palette = dict(zip(present, sns.color_palette("tab10", len(present))))
    ax.axhline(0, color="black", lw=0.6, ls="--")
    for g in present:
        d = table[table["gene"] == g]
        ax.fill_between(d.hours, d.ci_low, d.ci_high, color=palette[g], alpha=0.15, lw=0)
        ax.plot(d.hours, d.log2FC_vs_hPSC, color=palette[g], marker="o", ms=3, lw=1.2)
    # labels at 24 h, spread apart so they don't overlap
    end = table[table["hours"] == 24].set_index("gene")["log2FC_vs_hPSC"].sort_values()
    span = table["log2FC_vs_hPSC"].max() - table["log2FC_vs_hPSC"].min()
    ys = list(end.values)
    for i in range(1, len(ys)):
        ys[i] = max(ys[i], ys[i - 1] + 0.065 * span)
    for g, y0, y in zip(end.index, end.values, ys):
        ax.plot([24.3, 25.3], [y0, y], color=palette[g], lw=0.5)
        ax.text(25.5, y, g, color=palette[g], fontstyle="italic", fontsize=8, va="center")
    ax.set_xticks(hours)
    ax.set_xticklabels(["hPSC", "6", "12", "18", "24"])
    ax.set_xlim(-1, 30)
    ax.set_xlabel(xlabel)
    ax.set_ylabel(r"Log$_2$(fold change vs. hPSC)")
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    save(fig, name)
    return table


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[1])
    parser.add_argument("--h5-dir", type=Path, required=True)
    parser.add_argument("--gep-spectra", type=Path, required=True)
    args = parser.parse_args()
    OUT.mkdir(exist_ok=True)

    adata, counts = filter_and_normalize(load(args.h5_dir))
    print(counts.to_string())
    umap(adata)
    usage = gep_usage(adata, args.gep_spectra)
    print(usage.groupby("sample", observed=True)[LINEAGE_PROGRAMS].median().round(3).to_string())
    hpsc_expression(adata, ["SKIL", "NANOG", "PMEPA1", "BAMBI"], "hPSC_expression_TGFb_targets",
                    "Expression in hPSCs")
    hpsc_expression(adata, CASCADE, "hPSC_expression_UBE2Z_cascade", "Expression in hPSCs")
    pseudobulk(adata, TGFB_TARGETS, "Ecto", "pseudobulk_ectoderm_TGFb_targets", "Ectoderm (h)")
    pseudobulk(adata, CASCADE + STREAK_REFERENCE, "MPS", "pseudobulk_streak_UBE2Z_cascade",
               "Primitive streak (h)")


if __name__ == "__main__":
    main()
