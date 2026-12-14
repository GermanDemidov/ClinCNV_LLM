#!/usr/bin/env python3
"""Whole-sample view of a germline sample: copy number (ClinCNV <sample>_cov.seg) and BAF
(<sample>.tsv from --bafFolder), with the mosaic calls (<sample>_mosaic.tsv) and runs of
homozygosity (<sample>_ROH.tsv) shaded.

Usage:
  plot_mosaic_sample.py --folder res/normal/S1 --sample S1 [--baf bafs/S1.tsv] --out S1.png
"""
import argparse
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

COLOURS = {"loss": "#d62728", "gain": "#1f77b4", "CN-LOH": "#9467bd", "ROH": "#8c564b"}


def chrom_order(c):
    c = c.replace("chr", "")
    return (0, int(c)) if c.isdigit() else (1, {"X": 23, "Y": 24}.get(c, 25))


def read_rows(path, skip_prefix="#"):
    rows = []
    if not path or not os.path.exists(path):
        return rows
    with open(path) as fh:
        for line in fh:
            if line.startswith(skip_prefix) or line.startswith("ID\t"):
                continue
            rows.append(line.rstrip("\n").split("\t"))
    return rows


def read_table(path):
    header, rows = None, []
    if not path or not os.path.exists(path):
        return rows
    with open(path) as fh:
        for line in fh:
            if line.startswith("##"):
                continue
            f = line.rstrip("\n").split("\t")
            if header is None:
                header = [h.lstrip("#") for h in f]
            else:
                rows.append(dict(zip(header, f)))
    return rows


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--folder", required=True, help="ClinCNV output folder of the sample")
    ap.add_argument("--sample", required=True)
    ap.add_argument("--baf", help="BAF file of the sample")
    ap.add_argument("--out", required=True)
    ap.add_argument("--title", default="")
    ap.add_argument("--chrom", help="only these chromosomes, comma-separated (e.g. chr20 or chr7,chrX); "
                    "one chromosome is drawn with positions in Mb")
    args = ap.parse_args()

    cov = read_rows(os.path.join(args.folder, args.sample + "_cov.seg"))
    cov = [r for r in cov if len(r) >= 6 and float(r[5]) >= 0]
    chroms = sorted({r[1] for r in cov}, key=chrom_order)
    if args.chrom:
        wanted = ["chr" + c.replace("chr", "") for c in args.chrom.split(",")]
        chroms = [c for c in chroms if c in wanted]
        if not chroms:
            sys.exit("none of %s in the coverage file" % args.chrom)
    ends = {c: max(int(r[3]) for r in cov if r[1] == c) for c in chroms}
    offsets, pos = {}, 0
    for c in chroms:
        offsets[c] = pos
        pos += ends[c]
    total = pos

    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(20, 7.5), sharex=True, gridspec_kw={"height_ratios": [1.2, 1]})
    for k, c in enumerate(chroms):
        rows = sorted((r for r in cov if r[1] == c), key=lambda r: int(r[2]))
        x = np.array([offsets[c] + (int(r[2]) + int(r[3])) / 2 for r in rows])
        y = np.array([float(r[5]) for r in rows])
        col = "#555555" if k % 2 == 0 else "#999999"
        ax1.scatter(x, y, s=1 if len(chroms) > 1 else 4, c=col, alpha=0.25 if len(chroms) > 1 else 0.5, linewidths=0, rasterized=True)
        if len(y) > 50:
            w = max(25, len(y) // 100) if len(chroms) > 1 else max(10, len(y) // 60)
            idx = np.arange(0, len(y), max(1, w // 5))
            med = np.array([np.median(y[max(0, i - w):i + w + 1]) for i in idx])
            xm = x[idx]
            ax1.plot(xm, med, c="black", lw=1)
    ax1.set_ylim(0, 4)
    ax1.set_ylabel("copy number")
    for yl in (1, 2, 3):
        ax1.axhline(yl, c="#cccccc", lw=0.6, zorder=0)

    if args.baf and os.path.exists(args.baf):
        b = read_rows(args.baf, skip_prefix="#")
        for k, c in enumerate(chroms):
            rows = [r for r in b if r[0] == c]
            if not rows:
                continue
            x = np.array([offsets[c] + int(r[1]) for r in rows])
            y = np.array([float(r[4]) for r in rows])
            col = "#2ca02c" if k % 2 == 0 else "#17becf"
            ax2.scatter(x, y, s=1.5 if len(chroms) > 1 else 5, c=col, alpha=0.4 if len(chroms) > 1 else 0.6, linewidths=0, rasterized=True)
    else:
        ax2.text(0.5, 0.5, "no BAF file", transform=ax2.transAxes, ha="center")
    ax2.set_ylim(-0.02, 1.02)
    ax2.set_ylabel("BAF")

    legend = {}
    for name, kind_col in (("_mosaic.tsv", "type"), ("_ROH.tsv", None)):
        for r in read_table(os.path.join(args.folder, args.sample + name)):
            if r.get("chr") not in offsets:
                continue
            kind = r[kind_col] if kind_col else "ROH"
            x0, x1 = offsets[r["chr"]] + int(r["start"]), offsets[r["chr"]] + int(r["end"])
            for ax in (ax1, ax2):
                h = ax.axvspan(x0, x1, color=COLOURS.get(kind, "orange"), alpha=0.18, lw=0)
            label = kind if kind_col is None else "%s %s cell fraction %s" % (r["chr"], kind, r.get("cell_fraction", ""))
            legend[label] = h
    for c in chroms:
        for ax in (ax1, ax2):
            ax.axvline(offsets[c], c="#dddddd", lw=0.5)
    if len(chroms) == 1:
        step = 10e6 if ends[chroms[0]] > 60e6 else 5e6
        ticks = np.arange(0, ends[chroms[0]], step)
        ax2.set_xticks(ticks)
        ax2.set_xticklabels(["%d" % (t / 1e6) for t in ticks])
        ax2.set_xlabel("%s (Mb)" % chroms[0])
    else:
        ax2.set_xticks([offsets[c] + ends[c] / 2 for c in chroms])
        ax2.set_xticklabels([c.replace("chr", "") for c in chroms])
    ax2.set_xlim(0, total)
    header = ""
    mosaic_path = os.path.join(args.folder, args.sample + "_mosaic.tsv")
    if os.path.exists(mosaic_path):
        header = " | ".join(re.sub("^##", "", l.strip()) for l in open(mosaic_path) if l.startswith("##mosaic"))
    ax1.set_title("%s %s  %s" % (args.sample, args.title, header), fontsize=11, loc="left")
    if legend:
        ax1.legend(list(legend.values()), list(legend.keys()), loc="upper right", fontsize=8)
    fig.tight_layout()
    fig.savefig(args.out, dpi=110)


if __name__ == "__main__":
    main()
