#!/usr/bin/env python3
"""Figures for doc/benchmark/real_data_germline_test.md.

Numbers are the rare (population frequency < 1%) ONT long-read events from the score tables
(score_germline.py output; project files real-data-benchmark/): exome = 200 Broad exomes,
target-level calling with --lengthG 0; WGS = 199 30x genomes, chr1-3, 1 kb bins, --lengthG 0.
"raw" trusts the long-read truth fully, "corrected" leaves out truth events with no coverage change.
"""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = sys.argv[1] if len(sys.argv) > 1 else "doc/benchmark/images"
GROUPS = ["1", "2", "3-5", "6+", "all sizes"]
DATA = {
    "deletions": {
        "Exome": {"raw": [(64, 157), (60, 78), (38, 52), (19, 24), (181, 311)],
                  "corrected": [(64, 119), (60, 65), (38, 46), (19, 21), (181, 251)]},
        "Genome": {"raw": [(390, 473), (270, 310), (389, 444), (301, 332), (1350, 1559)],
                   "corrected": [(390, 413), (269, 276), (384, 390), (298, 298), (1341, 1377)]},
    },
    "duplications": {
        "Exome": {"raw": [(11, 82), (8, 24), (32, 44), (82, 137), (133, 287)],
                  "corrected": [(11, 34), (8, 16), (32, 41), (82, 135), (133, 226)]},
        "Genome": {"raw": [(31, 52), (18, 26), (30, 43), (115, 121), (194, 242)],
                   "corrected": [(31, 44), (18, 23), (27, 29), (98, 99), (174, 195)]},
    },
}
COL = {"Exome": ("#9dc8f7", "#257de0"), "Genome": ("#f9b99a", "#f47230")}
INK, INK2 = "#191919", "#666666"


def fig(kind):
    d = DATA[kind]
    f, ax = plt.subplots(figsize=(10, 4.6), dpi=150)
    w = 0.19
    order = [("Exome", "raw"), ("Exome", "corrected"), ("Genome", "raw"), ("Genome", "corrected")]
    for j, (seq, t) in enumerate(order):
        xs = [i + (j - 1.5) * (w + 0.015) for i in range(len(GROUPS))]
        vals = [100 * h / n for h, n in d[seq][t]]
        c = COL[seq][0 if t == "raw" else 1]
        bars = ax.bar(xs, vals, w, color=c, edgecolor="white", linewidth=1.5,
                      hatch="///" if t == "raw" else None,
                      label=f"{seq}, {'all long-read events' if t == 'raw' else 'confirmed by coverage'}")
        for x, v in zip(xs, vals):
            ax.text(x, v + 1.2, f"{v:.0f}", ha="center", va="bottom", fontsize=7.5, color=INK)
    ax.set_xticks(range(len(GROUPS)))
    unit = "exome targets / 1 kb genome windows"
    ax.set_xticklabels(GROUPS, color=INK)
    ax.set_xlabel(f"Size of the {kind[:-1]} ({unit})", color=INK2)
    ax.set_ylabel("Rare events found (%)", color=INK2)
    ax.set_ylim(0, 112)
    ax.set_yticks([0, 25, 50, 75, 100])
    ax.grid(axis="y", color="#e6e6e6", linewidth=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#bbbbbb")
    ax.tick_params(colors=INK2)
    ax.legend(frameon=False, fontsize=8, ncol=2, loc="upper left", bbox_to_anchor=(0, 1.16))
    ax.set_title(f"Rare {kind} (population frequency below 1%) found by ClinCNV", color=INK,
                 fontsize=11, loc="left", pad=34)
    f.tight_layout()
    f.savefig(f"{OUT}/real_data_germline_rare_{kind}_by_size.png")


for k in DATA:
    fig(k)
