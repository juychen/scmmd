#!/usr/bin/env python
"""Plots for the MAST-signature pseudobulk analysis (18 libraries)."""
import csv
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = "/data2st1/junyi/output/atac1112/dar/region_peak_f01_20k/pseudobulk_18lib"
COL = {"MC": "#d62728", "MW": "#1f77b4"}
REG_M = {"PFC": "o", "AMY": "s", "HIP": "^"}


def read_tsv(fn):
    with open(fn) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def main():
    smp = read_tsv(f"{OUT}/samples.tsv")
    sco = read_tsv(f"{OUT}/condition_scores.tsv")
    pca = json.load(open(f"{OUT}/pca.json"))

    # --- PCA -------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(5.2, 4.4))
    for r in smp:
        ax.scatter(
            float(r["PC1"]),
            float(r["PC2"]),
            c=COL[r["condition"]],
            marker=REG_M[r["region"]],
            s=70,
            edgecolor="k",
            linewidth=0.4,
        )
        ax.annotate(r["sample"], (float(r["PC1"]), float(r["PC2"])), fontsize=6, xytext=(3, 3), textcoords="offset points")
    ax.set_xlabel(f"PC1 ({pca['explained'][0]*100:.1f}%)")
    ax.set_ylabel(f"PC2 ({pca['explained'][1]*100:.1f}%)")
    ax.set_title("MAST-signature pseudobulk PCA (18 libraries)")
    fig.tight_layout()
    fig.savefig(f"{OUT}/PCA_18lib.png", dpi=200)
    fig.savefig(f"{OUT}/PCA_18lib.pdf")

    # --- condition score --------------------------------------------------
    fig, ax = plt.subplots(figsize=(7.2, 3.6))
    x = np.arange(len(sco))
    for i, r in enumerate(sco):
        ax.plot([i, i], [float(r["score_MCpeaks"]), float(r["score_MWpeaks"])], color="grey", lw=0.8, zorder=1)
    ax.scatter(x, [float(r["score_MCpeaks"]) for r in sco], c="#d62728", label="MC-high peaks", zorder=2)
    ax.scatter(x, [float(r["score_MWpeaks"]) for r in sco], c="#1f77b4", label="MW-high peaks", zorder=2)
    ax.set_xticks(x)
    ax.set_xticklabels([r["sample"] for r in sco], rotation=90, fontsize=7)
    ax.set_ylabel("mean z-score")
    ax.legend(frameon=False, fontsize=7)
    ax.set_title("Per-library signature score (MAST BH<0.05 peaks)")
    fig.tight_layout()
    fig.savefig(f"{OUT}/condition_score_18lib.png", dpi=200)

    # --- correlation heatmap ---------------------------------------------
    rows = list(csv.reader(open(f"{OUT}/distance_correlation.tsv"), delimiter="\t"))
    names = rows[0][1:]
    M = np.array([[float(v) for v in r[1:]] for r in rows[1:]])
    order = [l.split("\t")[0] for l in open(f"{OUT}/clust_order.txt")]
    idx = [names.index(n) for n in order]
    M = M[np.ix_(idx, idx)]
    fig, ax = plt.subplots(figsize=(7.5, 6.5))
    im = ax.imshow(M, cmap="RdBu_r", vmin=-1, vmax=1)
    ax.set_xticks(range(len(order)))
    ax.set_xticklabels(order, rotation=90, fontsize=6)
    ax.set_yticks(range(len(order)))
    ax.set_yticklabels([f"{n} ({'MC' if n.startswith('MC') else 'MW'})" for n in order], fontsize=6)
    fig.colorbar(im, ax=ax, shrink=0.7, label="Spearman r")
    ax.set_title("Sample correlation on MAST signature peaks")
    fig.tight_layout()
    fig.savefig(f"{OUT}/correlation_heatmap_18lib.png", dpi=200)
    print("figures written")


if __name__ == "__main__":
    main()
