"""Figures for assay relationships, matched validation and cross-study transfer."""

import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import leaves_list, linkage
from scipy.spatial.distance import squareform

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUT = ROOT / "figures"
OUT.mkdir(exist_ok=True)
plt.rcParams.update(
    {
        "font.size": 10,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.titleweight": "normal",
        "pdf.fonttype": 42,
        "savefig.facecolor": "white",
    }
)
NAVY = "#19536b"
GREEN = "#33865b"
ORANGE = "#bc6b23"
GRAY = "#8f969a"
DARK = "#303f45"
MODELS = [
    ("pI", ORANGE, -0.24, "Fv pI", "o"),
    ("single_best", GRAY, -0.08, "Best single", "s"),
    ("ridge", NAVY, 0.08, "Ridge", "D"),
    ("forest", GREEN, 0.24, "Forest", "^"),
]


def save(fig, name):
    for suffix in ("png", "pdf"):
        fig.savefig(OUT / f"{name}.{suffix}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def assay_name(s):
    return (
        s.replace("_", " ", 1)
        .replace("SGACSINS", "SGAC-SINS")
        .replace("ACSINS", "AC-SINS")
        .replace("CSIBLI", "CS-I BLI")
        .replace("HEP", "heparin")
    )


def interval(ax, estimate, y, lo, hi, color, marker="o", size=25):
    # Draw literal percentile bounds, which need not contain the estimate.
    ax.hlines(y, lo, hi, color=color, lw=1.4)
    ax.scatter(estimate, y, s=size, color=color, marker=marker, zorder=3)


def plot_correlations():
    d = pd.read_csv(RESULTS / "assay_corr_2017.csv", index_col=0)
    stats = json.loads((RESULTS / "assay_relationships.json").read_text())
    ratio = stats["pca"]["participation_ratio"]
    order = leaves_list(linkage(squareform(np.clip(1 - np.abs(d.values), 0, 2), checks=False), "average"))
    q = d.iloc[order, order]
    names = [assay_name(s).split(" ", 1)[1] for s in q.index]
    fig, ax = plt.subplots(figsize=(8.3, 7.2), layout="constrained")
    im = ax.imshow(q, cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set_xticks(range(len(q)), names, rotation=45, ha="right")
    ax.set_yticks(range(len(q)), names)
    for i in range(len(q)):
        for j in range(len(q)):
            value = q.iloc[i, j]
            ax.text(
                j,
                i,
                f"{value:.2f}",
                ha="center",
                va="center",
                fontsize=8,
                color="white" if abs(value) > 0.65 else DARK,
            )
    fig.colorbar(im, ax=ax, shrink=0.72, label="Spearman correlation (ρ)")
    ax.set_title(
        f"2017 assay relationships\n{stats['n_2017']} antibodies; "
        f"{len(q)} assays; participation ratio {ratio:.2f}",
        loc="left",
        pad=14,
    )
    save(fig, "01_assay_correlations")


def plot_predictors(cv):
    d = cv[(cv.scheme == "cdr_cluster") & cv.model.isin([m[0] for m in MODELS])]
    order = d[d.model == "ridge"].sort_values("ens_rho").assay.tolist()
    fig, ax = plt.subplots(figsize=(8.8, 10), layout="constrained")
    for model, color, offset, label, marker in MODELS:
        dd = d[d.model == model].set_index("assay").loc[order]
        y = np.arange(len(order)) + offset
        if model == "ridge":
            ax.hlines(y, dd.cluster_ci_lo, dd.cluster_ci_hi, color=color, lw=1, alpha=0.75)
        ax.scatter(dd.ens_rho, y, color=color, marker=marker, s=28, label=label, zorder=3)
    ax.axvline(0, color=GRAY, lw=0.9, ls="--")
    ax.set_yticks(
        range(len(order)),
        [f"{assay_name(s)} (n={int(d[d.assay == s].n.iloc[0])})" for s in order],
        fontsize=9,
    )
    ax.set_xlabel("Spearman ρ of repeat-averaged out-of-fold ranks")
    ax.set_title(
        "Sequence-derived predictors under CDR-cluster validation\n" "Ridge: 95% cluster-bootstrap intervals",
        loc="left",
    )
    ax.legend(ncol=4, loc="lower center", bbox_to_anchor=(0.5, -0.12), frameon=False)
    save(fig, "02_matched_predictors")


def plot_grouped_contrast(cv):
    d = pd.read_csv(RESULTS / "baselines_cv_contrasts.csv")
    d = d[d.contrast == "ridge_random_minus_grouped"].sort_values("est")
    ns = cv[(cv.scheme == "cdr_cluster") & (cv.model == "ridge")].set_index("assay")["n"]
    fig, ax = plt.subplots(figsize=(8.4, 9.1), layout="constrained")
    y = np.arange(len(d))
    interval(ax, d.est, y, d.cluster_lo, d.cluster_hi, NAVY)
    ax.axvline(0, color=GRAY, ls="--")
    ax.set_yticks(y, [f"{assay_name(s)} (n={int(ns.loc[s])})" for s in d.assay], fontsize=9)
    ax.set_xlabel("Random − CDR-grouped ridge Spearman ρ")
    ax.set_title(
        f"Random versus CDR-grouped validation\nMedian contrast {d.est.median():+.3f}; "
        "95% cluster-bootstrap intervals",
        loc="left",
    )
    save(fig, "03_random_vs_grouped")


def plot_transfer():
    d = pd.read_csv(RESULTS / "cross_study.csv")
    keys = ["train", "test", "n_train", "n_test"]
    pairs = d[keys].drop_duplicates().reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(9.2, 5.5), layout="constrained")
    for model, color, offset, label, marker in MODELS:
        dd = pairs.merge(d[d.model == model], on=keys)
        y = np.arange(len(pairs)) + offset
        ax.hlines(y, dd.ci_lo, dd.ci_hi, color=color, lw=1.2)
        ax.scatter(dd.rho_transfer, y, color=color, marker=marker, s=30, label=label)
    ax.axvline(0, color=GRAY, ls="--")
    ax.set_yticks(
        range(len(pairs)),
        [f"{assay_name(row.train)} → 2024\n({row.n_train} → {row.n_test})" for row in pairs.itertuples()],
        fontsize=9,
    )
    ax.set_xlabel("Spearman ρ in held-out study (95% antibody-bootstrap interval)")
    ax.set_title("Cross-study transfer to 43 IgGs", loc="left")
    ax.legend(ncol=4, loc="lower center", bbox_to_anchor=(0.5, -0.22), frameon=False)
    save(fig, "04_cross_study_transfer")


if __name__ == "__main__":
    plot_correlations()
    cv = pd.read_csv(RESULTS / "baselines_cv.csv")
    plot_predictors(cv)
    plot_grouped_contrast(cv)
    plot_transfer()
