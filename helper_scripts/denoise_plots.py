#!/usr/bin/env python3
"""Genome-wide plots for the --denoise report, from the dump of denoise_matrix_check.R.

Usage:
  python3 helper_scripts/denoise_plots.py --dump dump/hard --label noise_hard --out doc/benchmark/images \
      --samples TN03_T,TN10_T

Writes into --out:
  <label>_genome_<sample>.png   log2 ratio along the genome: noise-free, noisy, noisy + robust PCA k=1,
                                noisy + CNA-safe denoising, with the expected value of the truth
  <label>_heatmap.png           all tumors x genome (2 Mb bins): simulated CNAs (truth), data with
                                noise, simulated noise, removed by the CNA-safe denoising, denoised
                                data, data without noise
  <label>_signal.png            per CNA, median log2 ratio after denoising vs. noise-free, for robust
                                PCA k=1 and the CNA-safe version (recurrent CNAs highlighted)
  <label>_noise.png             per tumor, noise of the log2 ratio outside CNAs
"""

import argparse
import csv
import gzip
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

CHROMS = ["chr%d" % i for i in range(1, 23)]
GREY = "#9a9a9a"
INK = "#191919"
INK2 = "#666666"
BLUE = "#257de0"
ORANGE = "#f47230"
AQUA = "#00b894"
VIOLET = "#6a4ce2"
RUNS = [("noise_free", "data without noise (CNAs only)"), ("noisy_no_denoising", "data with noise (CNAs + noise), no denoising"),
        ("noisy_robust_pca_k_1", "data with noise, robust PCA k=1 (germline --denoise)"),
        ("noisy_cna_safe", "data with noise, CNA-safe denoising (tumor --denoise)")]

plt.rcParams.update({"font.size": 9, "axes.edgecolor": "#bbbbbb", "axes.labelcolor": INK2,
                     "xtick.color": INK2, "ytick.color": INK2, "axes.titlesize": 9,
                     "axes.titlecolor": INK, "axes.spines.top": False, "axes.spines.right": False})


def read_lfc(path):
    with gzip.open(path, "rt") as fh:
        r = csv.reader(fh, delimiter="\t")
        header = next(r)
        rows = list(r)
    chrom = np.array([x[0] for x in rows])
    start = np.array([int(float(x[1])) for x in rows])
    mat = np.array([[float(v) for v in x[2:]] for x in rows])
    return header[2:], chrom, start, mat


def genome_x(chrom, start):
    offs, x, ticks = {}, 0, []
    for c in CHROMS:
        m = chrom == c
        if not m.any():
            continue
        offs[c] = x
        ln = start[m].max()
        ticks.append((x + ln / 2, c[3:]))
        x += ln
    gx = np.array([offs.get(c, np.nan) for c in chrom]) + start
    return gx, ticks, [offs[c] for c in offs][1:]


def expected_track(truth, sample, chrom, start):
    """Expected log2 ratio per target from the truth (0 outside CNAs)."""
    e = np.zeros(len(chrom))
    for t in truth:
        if t["sample"] != sample:
            continue
        m = (chrom == t["chr"]) & (start >= int(float(t["start"])) - 1) & (start <= int(float(t["end"])))
        f = float(t["cell_fraction"])
        cn = int(t["major_cn"]) + int(t["minor_cn"])
        e[m] = np.log2(max(((1 - f) * 2 + f * cn) / 2, 1e-3))
    return e


def decorate(ax, ticks, borders):
    for b in borders:
        ax.axvline(b, color="#e4e4e4", lw=0.6, zorder=0)
    ax.set_xticks([t[0] for t in ticks])
    ax.set_xticklabels([t[1] if i % 2 == 0 or int(t[1]) < 12 else "" for i, t in enumerate(ticks)], fontsize=7)
    ax.tick_params(axis="x", length=0)


def plot_genome(dump, label, sample, out, data, truth, tumor_background=False):
    names, chrom, start, _ = data["noise_free"]
    j = names.index(sample)
    gx, ticks, borders = genome_x(chrom, start)
    exp = expected_track(truth, sample, chrom, start)
    rel = None
    if tumor_background:
        # the tumors are their own background: every tumor is divided by the median of all tumors,
        # so a CNA carried by more than half of them shifts the reference of every tumor
        allexp = np.column_stack([expected_track(truth, n, chrom, start) for n in names])
        rel = exp - np.median(allexp, axis=1)
    fig, axes = plt.subplots(len(RUNS), 1, figsize=(11, 7.2), sharex=True, sharey=True)
    for ax, (tag, title) in zip(axes, RUNS):
        y = data[tag][3][:, j]
        noise = np.median(np.abs(np.diff(y))) / 0.6745 / np.sqrt(2)
        ax.scatter(gx, np.clip(y, -2.2, 2.2), s=1.2, color=GREY, alpha=0.35, linewidths=0, rasterized=True)
        ax.plot(gx, exp, color=BLUE, lw=1.4, drawstyle="steps-mid", label="truth (vs. a diploid reference)")
        if rel is not None:
            ax.plot(gx, rel, color=ORANGE, lw=1.1, ls="--", drawstyle="steps-mid",
                    label="truth relative to the median of all tumors (the tumor background)")
        ax.set_ylim(-2.2, 2.2)
        ax.axhline(0, color="#cccccc", lw=0.6, zorder=0)
        ax.set_title("%s   (noise %.2f)" % (title, noise), loc="left")
        ax.set_ylabel("log2 ratio")
        decorate(ax, ticks, borders)
    axes[-1].set_xlabel("chromosome")
    if rel is not None:
        axes[0].legend(loc="upper right", fontsize=7, frameon=False, ncol=2)
        fig.suptitle("%s: log2 ratio per target (grey). Blue: simulated CNAs (truth). Orange: truth after dividing by the "
                     "median of all tumors,\nwhat the data can show with a tumor background (a CNA in most tumors "
                     "shifts the reference of every tumor)"
                     % sample, x=0.01, ha="left", fontsize=9.5, color=INK)
    else:
        fig.suptitle("%s: log2 ratio per target (grey). Blue: the simulated CNAs (truth, expected log2 ratio); "
                     "everything away from the blue line is noise"
                     % sample, x=0.01, ha="left", fontsize=10, color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.97 if rel is None else 0.95))
    fig.savefig(os.path.join(out, "%s_genome_%s.png" % (label, sample)), dpi=110)
    plt.close(fig)


def binned(chrom, start, mat, size=2_000_000):
    keys = []
    for c, s in zip(chrom, start):
        keys.append((CHROMS.index(c), s // size) if c in CHROMS else (99, 0))
    keys = np.array(keys)
    order = np.lexsort((keys[:, 1], keys[:, 0]))
    uniq, idx = np.unique(keys[order], axis=0, return_index=True)
    bounds = list(idx) + [len(order)]
    out = np.array([np.median(mat[order[bounds[i]:bounds[i + 1]]], axis=0) for i in range(len(uniq))])
    chrom_of_bin = uniq[:, 0]
    return out, chrom_of_bin


def plot_heatmap(label, out, data, truth):
    names, chrom, start, noisy = data["noisy_no_denoising"]
    den = data["noisy_cna_safe"][3]
    clean = data["noise_free"][3]
    expected = np.column_stack([expected_track(truth, n, chrom, start) for n in names])
    panels = [("1  simulated CNAs (truth):\nexpected log2 ratio", expected),
              ("2  data with noise\n= CNAs + noise", noisy),
              ("3  simulated noise\n= 2 minus 6", noisy - clean),
              ("4  removed by denoising\n= 2 minus 5 (estimated noise)", noisy - den),
              ("5  data after\nCNA-safe denoising", den),
              ("6  data without noise\n= CNAs only", clean)]
    fig, axes = plt.subplots(1, len(panels), figsize=(17, 5.6), sharey=True)
    cmap = plt.get_cmap("RdBu_r")
    for ax, (title, m) in zip(axes, panels):
        b, cb = binned(chrom, start, m)
        im = ax.imshow(b.T, aspect="auto", cmap=cmap, vmin=-0.6, vmax=0.6, interpolation="nearest")
        for k in np.where(np.diff(cb) != 0)[0]:
            ax.axvline(k + 0.5, color="white", lw=0.5)
        ax.set_title(title, loc="left", fontsize=8.5)
        ax.set_xticks([])
        ax.set_xlabel("genome (2 Mb bins, chr1 to chr22)", fontsize=7.5)
        ax.spines["left"].set_visible(False); ax.spines["bottom"].set_visible(False)
    axes[0].set_yticks(range(len(names)))
    axes[0].set_yticklabels(names, fontsize=5.5)
    cbar = fig.colorbar(im, ax=axes, fraction=0.012, pad=0.01)
    cbar.set_label("median log2 ratio in the bin")
    fig.suptitle("All tumors (rows), binned log2 ratio. Red and blue blocks are the simulated CNAs (panel 1), "
                 "present with and without noise (2, 6).\nThe noise (3) has no arm or chromosome structure (it also holds the "
                 "random read-count noise, which nothing removes); denoising removes the systematic part (4) and keeps the CNAs (5).",
                 x=0.01, ha="left", fontsize=9.5, color=INK)
    fig.savefig(os.path.join(out, "%s_heatmap.png" % label), dpi=110, bbox_inches="tight")
    plt.close(fig)


def read_cna(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def plot_signal(dump, label, out):
    fig, axes = plt.subplots(1, 2, figsize=(9, 4.3), sharex=True, sharey=True)
    for ax, (tag, title) in zip(axes, RUNS[2:]):
        rows = read_cna(os.path.join(dump, "cna_%s.tsv" % tag))
        ref = np.array([float(r["ref"]) for r in rows]); val = np.array([float(r["val"]) for r in rows])
        rec = np.array([r["kind"].startswith("recurrent") for r in rows])
        lim = (-2.3, 2.3)
        ax.plot(lim, lim, color="#cccccc", lw=1, zorder=0)
        ax.scatter(ref[~rec], val[~rec], s=9, color=BLUE, alpha=0.55, linewidths=0, label="other CNAs (%d)" % (~rec).sum())
        if rec.any():
            ax.scatter(ref[rec], val[rec], s=11, color=ORANGE, alpha=0.8, linewidths=0,
                       label="recurrent CNAs (%d)" % rec.sum())
        ax.set_xlim(lim); ax.set_ylim(lim)
        ax.set_title(title, loc="left", fontsize=8.5)
        ax.set_xlabel("median log2 ratio, noise-free")
        ax.legend(frameon=False, fontsize=7.5, loc="upper left")
    axes[0].set_ylabel("median log2 ratio, noisy after denoising")
    fig.suptitle("Per CNA: signal after denoising vs. noise-free (on the diagonal = untouched)",
                 x=0.01, ha="left", fontsize=10, color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(os.path.join(out, "%s_signal.png" % label), dpi=110)
    plt.close(fig)


def plot_noise(label, out, data, truth):
    names, chrom, start, _ = data["noise_free"]
    cols = [("noise_free", "noise-free", GREY), ("noisy_no_denoising", "noisy", ORANGE),
            ("noisy_cna_safe", "noisy, CNA-safe denoising", BLUE)]
    fig, ax = plt.subplots(figsize=(9, 3.4))
    for k, (tag, lab, colr) in enumerate(cols):
        m = data[tag][3]
        vals = []
        for j, s in enumerate(names):
            alt = expected_track(truth, s, chrom, start) != 0
            y = m[~alt, j]
            vals.append(1.4826 * np.median(np.abs(y - np.median(y))))
        ax.scatter(np.arange(len(names)) + (k - 1) * 0.22, vals, s=14, color=colr, label=lab, zorder=3)
    ax.set_xticks(range(len(names)))
    ax.set_xticklabels([n.replace("_T", "") for n in names], rotation=90, fontsize=6.5)
    ax.set_ylabel("noise (MAD of log2 ratio\noutside CNAs)")
    ax.set_ylim(bottom=0)
    ax.grid(axis="y", color="#eeeeee", lw=0.6)
    ax.legend(frameon=False, fontsize=7.5, ncol=3, loc="upper left")
    ax.set_title("Per tumor: noise of the log2 ratio outside CNAs", loc="left", fontsize=10)
    fig.tight_layout()
    fig.savefig(os.path.join(out, "%s_noise.png" % label), dpi=110)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dump", required=True)
    ap.add_argument("--label", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--samples", default="")
    ap.add_argument("--tumor-background", action="store_true",
                    help="the tumors were their own background: also draw the truth relative to the tumor median")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    data = {tag: read_lfc(os.path.join(args.dump, "lfc_%s.tsv.gz" % tag)) for tag, _ in RUNS}
    truth = read_cna_truth(os.path.join(args.dump, "truth.tsv"))
    for s in [x for x in args.samples.split(",") if x]:
        plot_genome(args.dump, args.label, s, args.out, data, truth, args.tumor_background)
    plot_heatmap(args.label, args.out, data, truth)
    plot_signal(args.dump, args.label, args.out)
    plot_noise(args.label, args.out, data, truth)


def read_cna_truth(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


if __name__ == "__main__":
    main()
