#!/usr/bin/env python3
"""Figures for doc/benchmark/real_data_germline_test.md.

Numbers are the rare (population frequency < 1%) ONT long-read events from the score tables
(score_germline.py output; project files real-data-benchmark/): exome = all 814 Broad exomes called as one cohort (scored in the 334 with long reads),
target-level calling with --lengthG 0; WGS = 199 30x genomes, chr1-5 (chrX reported separately), 1 kb bins, --lengthG 0.
"raw" trusts the long-read truth fully, "corrected" leaves out truth events with no coverage change.
usage: germline_report_figures.py OUTDIR [exome_sweep.tsv genome_sweep.tsv]  (threshold_sweep.py output)
"""
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = sys.argv[1] if len(sys.argv) > 1 else "doc/benchmark/images"
GROUPS = ["1", "2", "3-5", "6+", "all sizes"]
DATA = {
    "deletions": {
        "Exome": {"raw": [(142, 273), (90, 119), (56, 80), (31, 38), (319, 510)],
                  "corrected": [(142, 207), (90, 102), (55, 64), (31, 33), (318, 406)]},
        "Genome": {"raw": [(595, 713), (415, 470), (649, 734), (465, 527), (2124, 2444)],
                   "corrected": [(592, 621), (414, 421), (643, 651), (456, 459), (2105, 2152)]},
    },
    "duplications": {
        "Exome": {"raw": [(30, 163), (21, 48), (55, 78), (134, 212), (240, 501)],
                  "corrected": [(30, 71), (21, 34), (55, 67), (134, 209), (240, 381)]},
        "Genome": {"raw": [(36, 74), (24, 38), (56, 78), (188, 201), (304, 391)],
                   "corrected": [(36, 54), (23, 29), (53, 62), (164, 165), (276, 310)]},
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


# score-threshold sweep (threshold_sweep.py): (min loglik, rare deletions found, corrected truth total,
# deletion calls in HGSVC3 samples, of them confirmed)
SWEEP = {}


def load_sweep(path, name):
    rows = []
    for l in open(path).readlines()[1:]:
        x = l.rstrip("\n").split("\t")
        rows.append((float(x[1]), int(x[8]), int(x[9]), int(x[14]), int(x[15])))
    SWEEP[name] = sorted(rows)


def fig_sweep():
    f, ax = plt.subplots(figsize=(7.2, 5.2), dpi=150)
    for seq, rows in SWEEP.items():
        c = COL[seq][1]
        rec = [100 * r[1] / r[2] for r in rows]
        pre = [100 * r[4] / r[3] for r in rows]
        ax.plot(rec, pre, color=c, linewidth=2, marker="o", markersize=7,
                markeredgecolor="white", markeredgewidth=1.5, label=seq, zorder=3)
        for r, x, y in zip(rows, rec, pre):
            if r[0] in (0, 40, 60, 100, 150):
                ax.annotate("all calls" if r[0] == 0 else f"\u2265{r[0]:.0f}", (x, y), xytext=(6, 5),
                            textcoords="offset points", fontsize=7.5, color=INK2)
    ax.set_xlabel("Rare deletions found (%, confirmed by coverage)", color=INK2)
    ax.set_ylabel("Deletion calls confirmed by long reads (%)", color=INK2)
    ax.set_xlim(0, 105)
    ax.set_ylim(0, 100)
    ax.grid(color="#e6e6e6", linewidth=0.8)
    ax.set_axisbelow(True)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    for sp in ("left", "bottom"):
        ax.spines[sp].set_color("#bbbbbb")
    ax.tick_params(colors=INK2)
    ax.legend(frameon=False, fontsize=9, loc="upper right")
    ax.set_title("Raising the minimum call score: fewer calls, more of them real", color=INK,
                 fontsize=11, loc="left")
    f.tight_layout()
    f.savefig(f"{OUT}/real_data_germline_score_threshold_precision_recall.png")


for k in DATA:
    fig(k)
if len(sys.argv) > 2:  # sweep tables: Exome.tsv [Genome.tsv]
    for path, name in zip(sys.argv[2:], ("Exome", "Genome")):
        load_sweep(path, name)
    fig_sweep()
