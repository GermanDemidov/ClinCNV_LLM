#!/usr/bin/env python3
"""Breakpoint accuracy figures for doc/benchmark/real_data_germline_test.md.

    breakpoint_figures.py bp_exome.tsv bp_genome.tsv OUTDIR

Inputs come from breakpoint_accuracy.py. Writes three PNGs (exome in targets,
genome events up to 5 kb in bp, genome events above 5 kb in % of the event length)
and prints the summary numbers used in the report.
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

INK, INK2 = "#1f1f1f", "#555555"
KIND = {"del": ("Deletions", "#257de0"), "dup": ("Duplications", "#c2410c")}


def load(path):
    d = pd.read_csv(path, sep="\t")
    return d.drop_duplicates(["kind", "sample", "chr", "start", "end", "side"])


def bars(ax, d, col, edges, labels, xlabel, title, note):
    x = np.arange(len(labels))
    w = 0.38
    for i, k in enumerate(("del", "dup")):
        v = d[d.kind == k][col].to_numpy()
        n = len(v)
        cnt = np.histogram(np.clip(v, edges[0] + 1e-9, edges[-1] - 1e-9), bins=edges)[0]
        pct = 100 * cnt / n
        name, c = KIND[k]
        ax.bar(x + (i - 0.5) * w, pct, w, color=c, edgecolor="white", linewidth=1.5,
               label=f"{name} ({n // 2:,} events, {n:,} breakpoints)", zorder=3)
    ax.set_xticks(x)
    ax.set_xticklabels(labels, color=INK, fontsize=8)
    ax.set_xlabel(xlabel, color=INK2)
    ax.set_ylabel("Breakpoints (%)", color=INK2)
    ax.grid(axis="y", color="#e6e6e6", linewidth=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#bbbbbb")
    ax.tick_params(colors=INK2)
    ax.legend(frameon=False, fontsize=8.5, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=2)
    ax.set_title(title, color=INK, fontsize=11, loc="left", pad=26)
    ax.text(0, -0.27, note, transform=ax.transAxes, fontsize=7.5, color=INK2, va="top")


def summary(d, col, cuts, label):
    for k in ("del", "dup"):
        v = d[d.kind == k][col]
        a = v.abs()
        s = ", ".join(f"<= {c}: {100 * (a <= c).mean():.0f}%" for c in cuts)
        print(f"{label} {k}: n_events={len(v) // 2} median |err|={a.median():.1f} {s} "
              f"too short {100 * (v < 0).mean():.0f}% too long {100 * (v > 0).mean():.0f}% "
              f"split calls {100 * (d[d.kind == k].n_calls > 1).mean():.0f}%")


def main():
    ex, ge, out = load(sys.argv[1]), load(sys.argv[2]), sys.argv[3]
    short = ge[ge.length <= 5000].copy()
    long_ = ge[ge.length > 5000].copy()
    long_["error_pct"] = 100 * long_.error_bp / long_.length
    summary(ex, "error_targets", (0, 1, 2), "exome targets")
    summary(short, "error_bp", (250, 500, 1000), "genome <=5kb bp")
    summary(long_, "error_pct", (2, 5, 10, 25), "genome >5kb pct")
    summary(long_, "error_bp", (500, 1000), "genome >5kb bp")

    edges = np.array([-100, -3.5, -2.5, -1.5, -0.5, 0.5, 1.5, 2.5, 3.5, 100])
    labels = ["-4 or\nmore", "-3", "-2", "-1", "0\n(exact)", "+1", "+2", "+3", "+4 or\nmore"]
    f, ax = plt.subplots(figsize=(8, 4.4), dpi=150)
    bars(ax, ex, "error_targets", edges, labels, "Breakpoint error (targets)",
         "Exomes: where calls start and end, in targets",
         "Expected breakpoint = first/last target lying fully inside the long-read event. "
         "Minus = call too short, plus = call too long.\n"
         "332 Broad exomes, rare (<1%) events found by ClinCNV.")
    f.subplots_adjust(bottom=0.3, top=0.84)
    f.savefig(f"{out}/real_data_germline_breakpoints_exome.png")

    edges = np.array([-1e9, -1500, -1000, -750, -500, -250, -0.5, 250, 500, 750, 1000, 1500, 1e9])
    labels = ["< -1.5k", "-1.5k\nto -1k", "-1k to\n-750", "-750 to\n-500", "-500 to\n-250", "-250\nto 0",
              "0 to\n250", "250 to\n500", "500 to\n750", "750 to\n1k", "1k to\n1.5k", "> 1.5k"]
    f, ax = plt.subplots(figsize=(9, 4.4), dpi=150)
    bars(ax, short, "error_bp", edges, labels, "Breakpoint error (bp)",
         "Genomes, events up to 5 kb: distance to the long-read breakpoint",
         "Genome bins are 1 kb, so even a perfect call can be up to 1 kb off. "
         "Minus = call too short, plus = call too long.\n"
         "199 genomes, chr1-5, rare (<1%) events found by ClinCNV.")
    f.subplots_adjust(bottom=0.3, top=0.84)
    f.savefig(f"{out}/real_data_germline_breakpoints_genome_up_to_5kb.png")

    edges = np.array([-1e9, -25, -10, -5, -2, -1e-6, 2, 5, 10, 25, 1e9])
    labels = ["< -25%", "-25 to\n-10%", "-10 to\n-5%", "-5 to\n-2%", "-2 to\n0%",
              "0 to\n2%", "2 to\n5%", "5 to\n10%", "10 to\n25%", "> 25%"]
    f, ax = plt.subplots(figsize=(9, 4.4), dpi=150)
    bars(ax, long_, "error_pct", edges, labels, "Breakpoint error (% of the event length)",
         "Genomes, events above 5 kb: distance to the long-read breakpoint, relative",
         "Error divided by the long-read event length. Minus = call too short, plus = call too long.\n"
         "199 genomes, chr1-5, rare (<1%) events found by ClinCNV.")
    f.subplots_adjust(bottom=0.3, top=0.84)
    f.savefig(f"{out}/real_data_germline_breakpoints_genome_above_5kb.png")


if __name__ == "__main__":
    main()
