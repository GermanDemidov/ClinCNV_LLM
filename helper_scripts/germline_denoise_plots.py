#!/usr/bin/env python3
"""Plots for the germline --denoise (robust PCA) benchmark.

Usage:
  python3 helper_scripts/germline_denoise_plots.py --out doc/benchmark/images \\
      --check "noise sd 0.1=chk01" --check "noise sd 0.2=chk02" --check "noise sd 0.3=chk03" \\
      --genome chk02:GL05 --sweep sweep_results.tsv

--check LABEL=DIR   output folder of helper_scripts/germline_denoise_check.R (repeatable)
--genome DIR:SAMPLE sample drawn along the genome from that check folder
--sweep TSV         results of full ClinCNV runs: cohort, denoise, target_sens, target_prec, recall_found,
                    recall_total, found_0_0, found_1_0, found_2_1,
                    false_calls (or false_autosomal and false_xy)

Writes germline_denoise_matrix.png (noise and CNV signal kept vs. --denoise), germline_denoise_cnvs_<sample>.png (zoom on its CNVs)
and germline_denoise_calling.png (from --sweep).
"""
import argparse
import csv
import gzip
import os
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

INK, INK2, GREY, BLUE = "#191919", "#666666", "#9a9a9a", "#257de0"
LEVELS = ["#9ecae9", "#4a90d9", "#08306b"]  # one hue, light to dark = weak to strong noise
plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.titlesize": 9.5,
                     "axes.titlecolor": INK, "axes.spines.top": False, "axes.spines.right": False})


def strength(run):
    return 0.0 if run == "noisy" else float(run.split("--denoise ")[1]) if "--denoise" in run else None


def read_tsv(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def plot_matrix(checks, out):
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.4))
    clean = None
    for k, (label, d) in enumerate(checks):
        noise = defaultdict(list)
        for r in read_tsv(os.path.join(d, "noise.tsv")):
            noise[r["run"]].append(float(r["mad"]))
        clean = np.median(noise["noise-free"])
        runs = sorted([r for r in noise if strength(r) is not None], key=strength)
        xs = [strength(r) for r in runs]
        axes[0].plot(xs, [np.median(noise[r]) for r in runs], "-o", ms=4, lw=2, color=LEVELS[k], label=label)
        sig = defaultdict(lambda: defaultdict(list))
        for r in read_tsv(os.path.join(d, "signal.tsv")):
            ref = float(r["ref"])
            if abs(ref) >= 0.2 and r["state"] in ("1/0", "2/1"):
                sig[r["state"]][r["run"]].append(float(r["val"]) / ref)
        for ax, st in zip(axes[1:], ("2/1", "1/0")):
            ax.plot(xs, [100 * np.median(sig[st][r]) for r in runs], "-o", ms=4, lw=2, color=LEVELS[k], label=label)
    axes[0].axhline(clean, color=GREY, lw=1, ls="--")
    axes[0].text(2.0, clean, "noise-free", color=INK2, fontsize=7.5, ha="right", va="bottom")
    axes[0].set_ylabel("noise (median MAD of log2 ratio\noutside CNVs)")
    axes[0].set_title("Noise left after denoising", loc="left")
    axes[0].set_ylim(bottom=0)
    for ax, st, name in zip(axes[1:], ("2/1", "1/0"), ("duplications 2/1", "deletions 1/0")):
        ax.axhline(100, color=GREY, lw=1, ls="--")
        ax.set_ylim(0, 115)
        ax.set_ylabel("% of the noise-free log2 ratio kept")
        ax.set_title("Signal kept: %s" % name, loc="left")
    for ax in axes:
        ax.set_xlabel("--denoise (0 = off)")
        ax.set_xticks([0, 0.5, 1, 1.5, 2])
        ax.grid(axis="y", color="#eeeeee", lw=0.6)
    axes[0].legend(frameon=False, fontsize=7.5, loc="upper right")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "germline_denoise_matrix.png"), dpi=110)
    plt.close(fig)


def read_lfc(path):
    with gzip.open(path, "rt") as fh:
        r = csv.reader(fh, delimiter="\t")
        head = next(r)
        rows = list(r)
    chrom = np.array([x[0] for x in rows]); start = np.array([int(x[1]) for x in rows])
    return head[3:], chrom, start, np.array([[float(v) for v in x[3:]] for x in rows])


def plot_genome(d, sample, out, flank=60, max_cnvs=5):
    """Zoom on the germline CNVs of one sample (+-flank targets), one row per run."""
    panels = [("noise_free", "no noise"), ("noisy", "noise, no denoising"),
              ("noisy_denoise_1", "noise, --denoise 1"), ("noisy_denoise_2", "noise, --denoise 2")]
    truth = [r for r in read_tsv(os.path.join(d, "signal.tsv")) if r["sample"] == sample and r["run"] == "noise-free"]
    truth = sorted(truth, key=lambda t: -int(t["n_targets"]))
    first_per_state = [next(t for t in truth if t["state"] == st) for st in ("1/0", "0/0", "2/1")
                       if any(t["state"] == st for t in truth)]
    truth = (first_per_state + [t for t in truth if t not in first_per_state])[:max_cnvs]
    data = {tag: read_lfc(os.path.join(d, "lfc_%s.tsv.gz" % tag)) for tag, _ in panels}
    names, chrom, start, _ = data["noise_free"]
    j = names.index(sample)
    fig, axes = plt.subplots(len(panels), len(truth), figsize=(2.3 * len(truth) + 1.2, 6.4),
                             sharey=True, squeeze=False)
    for c, t in enumerate(truth):
        first = int(np.where((chrom == t["chr"]) & (start >= int(t["start"]) - 1))[0][0])
        n = int(t["n_targets"])
        lo, hi = max(first - flank, 0), min(first + n + flank, len(chrom))
        cn = sum(int(v) for v in t["state"].split("/"))
        lev = max(np.log2(max(cn, 0.05) / 2), -2.1)
        for r, (tag, title) in enumerate(panels):
            ax = axes[r][c]
            y = data[tag][3][lo:hi, j]
            xs = np.arange(lo, hi) - first
            ax.scatter(xs, np.clip(y, -2.05, 1.5), s=5, color=GREY, alpha=0.7, linewidths=0)
            ax.plot([-flank, 0, 0, n, n, flank + n], [0, 0, lev, lev, 0, 0], color=BLUE, lw=1.4)
            ax.set_ylim(-2.2, 1.5)
            ax.axhline(0, color="#dddddd", lw=0.6, zorder=0)
            if r == 0:
                ax.set_title("%s %s, %d targets" % (t["chr"], t["state"], n), loc="left", fontsize=8.5)
            if c == 0:
                ax.set_ylabel("%s\nlog2 ratio" % title, fontsize=8)
            if r == len(panels) - 1:
                ax.set_xlabel("targets from CNV start", fontsize=8)
            else:
                ax.tick_params(labelbottom=False)
    fig.suptitle("%s: log2 ratio vs. the cohort median around its largest germline CNVs (grey); blue: truth"
                 % sample, x=0.01, ha="left", fontsize=10, color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.95))
    fig.savefig(os.path.join(out, "germline_denoise_cnvs_%s.png" % sample), dpi=110)
    plt.close(fig)


def false_calls(r):
    if "false_calls" in r:
        return int(r["false_calls"])
    return int(r["false_autosomal"]) + int(r["false_xy"])


def plot_calling(path, out, labels):
    rows = read_tsv(path)
    fig, axes = plt.subplots(1, 3, figsize=(11, 3.4))
    cohorts = [c for c in labels if any(r["cohort"] == c for r in rows)]
    for k, c in enumerate(cohorts):
        rr = sorted([r for r in rows if r["cohort"] == c], key=lambda r: float(r["denoise"]))
        xs = [float(r["denoise"]) for r in rr]
        col = GREY if c == "clean" else LEVELS[min(k - 1, 2)] if "clean" in cohorts else LEVELS[k]
        lab = labels[c]
        axes[0].plot(xs, [int(r["recall_found"]) for r in rr], "-o", ms=4, lw=2, color=col, label=lab)
        axes[1].plot(xs, [int(r["found_2_1"].split("/")[0]) for r in rr], "-o", ms=4, lw=2, color=col, label=lab)
        axes[2].plot(xs, [false_calls(r) for r in rr], "-o", ms=4, lw=2, color=col, label=lab)
    tot = int(rows[0]["recall_total"])
    axes[0].set_title("Germline CNVs found (of %d)" % tot, loc="left")
    axes[1].set_title("Duplications 2/1 found", loc="left")
    axes[2].set_title("False calls (no true CNV, incl. chrX/Y)", loc="left")
    for ax in axes:
        ax.set_xlabel("--denoise (0 = off)")
        ax.set_xticks([0, 0.5, 1, 1.5, 2])
        ax.grid(axis="y", color="#eeeeee", lw=0.6)
        ax.set_ylim(bottom=0)
    axes[0].legend(frameon=False, fontsize=7.5, loc="lower left")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "germline_denoise_calling.png"), dpi=110)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", required=True)
    ap.add_argument("--check", action="append", default=[])
    ap.add_argument("--genome")
    ap.add_argument("--sweep")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    checks = [tuple(c.split("=", 1)) for c in args.check]
    if checks:
        plot_matrix(checks, args.out)
    if args.genome:
        d, s = args.genome.rsplit(":", 1)
        plot_genome(d, s, args.out)
    if args.sweep:
        plot_calling(args.sweep, args.out, {"clean": "noise-free", "n0.1": "noise sd 0.1",
                                            "n0.2": "noise sd 0.2", "n0.3": "noise sd 0.3"})


if __name__ == "__main__":
    main()
