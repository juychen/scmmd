#!/usr/bin/env python
"""Region-wise MAST-signature separation of the 18 snATAC libraries."""
import csv

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = "/data2st1/junyi/output/atac1112/dar/region_peak_f01_20k/pseudobulk_18lib"
COL = {"MC": "#d62728", "MW": "#1f77b4"}


def read_tsv(fn):
    with open(fn) as fh:
        return list(csv.reader(fh, delimiter="\t"))


def main():
    feats = read_tsv(f"{OUT}/features.tsv")[1:]
    smp = read_tsv(f"{OUT}/samples.tsv")[1:]
    C = np.load(f"{OUT}/counts.npy")
    names = [s[0] for s in smp]
    regs = np.array([s[1] for s in smp])
    conds = np.array([s[2] for s in smp])
    tot = np.array([float(s[4]) for s in smp])
    reg_of = np.array([f[0] for f in feats])
    coef = np.array([float(f[2]) for f in feats])
    cpm = np.log1p(C / tot[:, None] * 1e6)

    fig, axes = plt.subplots(1, 4, figsize=(15, 4.2))
    rows = []
    for ax, reg in zip(axes[:3], ["PFC", "AMY", "HIP"]):
        idx = np.where(regs == reg)[0]
        fidx = np.where(reg_of == reg)[0]
        X = cpm[np.ix_(idx, fidx)]
        Z = (X - X.mean(axis=0)) / (X.std(axis=0) + 1e-9)
        mc = coef[fidx] > 0
        s_mc = Z[:, mc].mean(axis=1)
        s_mw = Z[:, ~mc].mean(axis=1)
        delta = s_mc - s_mw
        for k, i in enumerate(idx):
            ax.scatter(
                s_mc[k],
                s_mw[k],
                c=COL[conds[i]],
                marker={"PFC": "o", "AMY": "s", "HIP": "^"}[reg],
                s=90,
                edgecolor="k",
                linewidth=0.4,
            )
            ax.annotate(names[i], (s_mc[k], s_mw[k]), fontsize=6, xytext=(3, 3), textcoords="offset points")
            rows.append((names[i], reg, conds[i], s_mc[k], s_mw[k], delta[k]))
        ax.axhline(0, color="grey", lw=0.5)
        ax.axvline(0, color="grey", lw=0.5)
        ax.set_xlabel("MC-high peak score (z)")
        ax.set_ylabel("MW-high peak score (z)")
        ax.set_title(f"{reg}: MC (red) vs MW (blue)")
        ax.set_xlim(-3, 3)
        ax.set_ylim(-3, 3)

    # delta barplot
    ax = axes[3]
    order = np.argsort([r[5] for r in rows])
    rr = [rows[i] for i in order]
    ax.barh(np.arange(len(rr)), [r[5] for r in rr], color=[COL[r[2]] for r in rr])
    ax.set_yticks(np.arange(len(rr)))
    ax.set_yticklabels([r[0] for r in rr], fontsize=6)
    ax.axvline(0, color="k", lw=0.8)
    ax.set_xlabel("delta = MCscore - MWscore")
    ax.set_title("Condition score per library")
    fig.tight_layout()
    fig.savefig(f"{OUT}/regionwise_signature.png", dpi=200)
    fig.savefig(f"{OUT}/regionwise_signature.pdf")

    with open(f"{OUT}/regionwise_scores.tsv", "w") as fh:
        fh.write("sample\tregion\tcondition\tscore_MCpeaks\tscore_MWpeaks\tdelta\n")
        for r in rows:
            fh.write(f"{r[0]}\t{r[1]}\t{r[2]}\t{r[3]:.4f}\t{r[4]:.4f}\t{r[5]:.4f}\n")
    print("written; separated samples:",
          sum(1 for r in rows if (r[2] == "MC" and r[5] > 0) or (r[2] == "MW" and r[5] < 0)),
          "/", len(rows))


if __name__ == "__main__":
    main()
