#!/usr/bin/env python3
"""True vs false deletion calls: figure and numbers for the real-data germline report.

    fp_figure.py feat_exome.tsv feat_genome.tsv OUTDIR

Inputs come from call_features.py. Prints medians, separation (AUC: the chance that a
random confirmed call ranks better than a random unconfirmed one; 0.5 = no separation)
and q-value filters, and draws the share of confirmed rare calls in five equal groups
of each feature.
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

INK, INK2 = "#1f1f1f", "#555555"
# feature, direction that should mean "more likely real", colour, marker
FEATS = [("loglik", 1, "Score", "#257de0", "o"),
         ("loglik_per_region", 1, "Score per target / per kb", "#f47230", "s"),
         ("qvalue", -1, "q-value (reversed)", "#00b894", "D"),
         ("length", 1, "Length", "#f2a600", "^")]


def auc(x, y):
    r = pd.Series(x).rank().to_numpy()
    n1 = y.sum()
    n0 = len(y) - n1
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * n0)


def main():
    data = {"Exome": pd.read_csv(sys.argv[1], sep="\t"), "Genome, chr1-5": pd.read_csv(sys.argv[2], sep="\t")}
    out = sys.argv[3]
    for name, d in data.items():
        for lab, dd in (("all", d), ("rare", d[d.rare == 1])):
            y = dd.true_call.to_numpy()
            print(f"{name} {lab}: {len(dd)} calls, {y.sum()} confirmed ({100 * y.mean():.0f}%)")
            for k in ("length", "n_regions", "loglik", "loglik_per_region", "loglik_per_kb", "qvalue"):
                x = dd[k].to_numpy()
                a = auc(x, y)
                if k == "qvalue":
                    a = 1 - a
                print(f"   {k:18s} median confirmed {np.median(x[y == 1]):9.4g}  unconfirmed "
                      f"{np.median(x[y == 0]):9.4g}  AUC {a:.2f}")
            T = y.sum()
            for q in (0.001, 0.01, 0.05):
                k = dd[dd.qvalue <= q]
                print(f"   q <= {q}: keeps {100 * len(k) / len(dd):.0f}% of calls, {100 * k.true_call.sum() / T:.0f}% "
                      f"of confirmed, precision {100 * k.true_call.mean():.0f}%")
            for cn in (0, 1):
                k = dd[dd.cn == cn]
                print(f"   CN {cn}: {len(k)} calls, {100 * k.true_call.mean():.0f}% confirmed")

    f, axs = plt.subplots(1, 2, figsize=(10, 4.4), dpi=150, sharey=True)
    for ax, (name, d) in zip(axs, data.items()):
        # many calls share q = 0: ties are broken at random (fixed seed), not by file order
        r = d[d.rare == 1].sample(frac=1, random_state=1)
        for k, sign, lab, col, m in FEATS:
            g = pd.qcut((sign * r[k]).rank(method="first"), 5, labels=False)
            v = 100 * r.groupby(g).true_call.mean()
            ax.plot(range(1, 6), v.to_numpy(), color=col, marker=m, markersize=7, linewidth=2,
                    markeredgecolor="white", markeredgewidth=1.2, label=lab, zorder=3)
        ax.axhline(100 * r.true_call.mean(), color="#999999", linewidth=1, linestyle="--", zorder=2)
        ax.text(5.15, 100 * r.true_call.mean(), "all rare\ncalls", fontsize=7, color=INK2, va="center")
        ax.set_xticks(range(1, 6))
        ax.set_xticklabels(["lowest\n20%", "", "middle", "", "highest\n20%"], color=INK, fontsize=8)
        ax.set_xlim(0.7, 5.8)
        ax.set_title(f"{name}: {len(r)} rare deletion calls", color=INK, fontsize=10.5, loc="left")
        ax.grid(axis="y", color="#e6e6e6", linewidth=0.8)
        ax.set_axisbelow(True)
        for s in ("top", "right"):
            ax.spines[s].set_visible(False)
        for s in ("left", "bottom"):
            ax.spines[s].set_color("#bbbbbb")
        ax.tick_params(colors=INK2)
        ax.set_xlabel("Calls sorted into five equal groups by each value", color=INK2, fontsize=9)
    axs[0].set_ylabel("Calls confirmed by long reads (%)", color=INK2)
    axs[0].set_ylim(0, 100)
    h, _ = axs[0].get_legend_handles_labels()
    f.legend(h, ["Score", "Score per target (exome) / per kb (genome)",
                 "q-value (reversed: lowest q = highest group)", "Length"],
             loc="upper center", ncol=2, frameon=False, fontsize=8.5, bbox_to_anchor=(0.5, 1.0))
    f.subplots_adjust(top=0.78, bottom=0.17, wspace=0.12, left=0.07, right=0.96)
    f.savefig(f"{out}/real_data_germline_true_vs_false_calls.png")


if __name__ == "__main__":
    main()
