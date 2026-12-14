#!/usr/bin/env python3
"""Summary figures of the real-data tumor-only report (doc/benchmark/real_data_tumor_only_test.md).

fig1: what to expect - CNAs found by size, calls confirmed by cell fraction, off-target setups
      (numbers from the score tables of score_tumor_only.py, on-target run unless stated)
fig2: ploidy of the 36 karyotyped lines, every tool against the karyotype
fig3: --triploid reruns against the consensus of the other tools
fig_purity: purity of every cell line, ABSOLUTE and ClinCNV (--tumors)
fig_header: an example of the header lines that advise a rerun (--header-example)

usage: tumor_only_summary_figs.py --karyo karyo_compare.tsv --trip trip_compare.tsv --outdir doc/benchmark/images
       (karyo_compare.tsv / trip_compare.tsv: per-line ploidies, columns as written by the benchmark scripts;
       optional column 'advice' = the baseline test's pick with the final code)
"""
import argparse
import os

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

GAIN, LOSS, AQUA, ORANGE, BLUE = "#2471a3", "#c0392b", "#00b894", "#f47230", "#257de0"
INK, MUTED, GRID = "#222222", "#6b6b6b", "#e6e6e6"


def style(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#999999")
    ax.tick_params(labelsize=8, colors=INK)
    ax.grid(axis="y", color=GRID, lw=0.6)
    ax.set_axisbelow(True)


def fig1(out):
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.2), gridspec_kw={"wspace": 0.32})
    # a: found by size (array CNAs, confirmed by coverage / all)
    sizes = ["1-9", "10-30", "31-100", "101-300", ">300"]
    g_all, g_conf = [24, 38, 59, 88, 98], [28, 45, 69, 89, 98]
    l_all, l_conf = [7, 31, 63, 82, 90], [9, 36, 70, 85, 91]
    ax = axs[0]
    xs = np.arange(len(sizes))
    ax.plot(xs, g_conf, color=GAIN, lw=2, marker="o", ms=6, label="gains")
    ax.plot(xs, l_conf, color=LOSS, lw=2, marker="o", ms=6, label="losses")
    ax.plot(xs, g_all, color=GAIN, lw=1, ls="--", alpha=0.7)
    ax.plot(xs, l_all, color=LOSS, lw=1, ls="--", alpha=0.7)
    for v, c, dy in ((g_conf[-1], GAIN, 4), (l_conf[-1], LOSS, -9)):
        ax.annotate(f"{v}%", (xs[-1], v), xytext=(4, dy), textcoords="offset points", fontsize=8, color=INK)
    ax.set_xticks(xs, sizes)
    ax.set_ylim(0, 105)
    ax.set_xlabel("array CNA size (exome targets)", fontsize=9)
    ax.set_ylabel("array CNAs found by ClinCNV (%)", fontsize=9)
    ax.set_title("a  Large CNAs are found", fontsize=10, loc="left", weight="bold")
    ax.legend(fontsize=8, frameon=False, loc="upper left", title="solid: confirmed truth\ndashed: all array CNAs",
              title_fontsize=7)
    style(ax)
    # b: confirmed by call cell fraction
    cf = ["<=0.2", "0.2-0.3", "0.3-0.5", "0.5-0.8", "0.8-1"]
    g, gn = [25, 65, 94, 97, 98], [1231, 1076, 1051, 1745, 2153]
    l, ln = [26, 50, 75, 82, 93], [186, 151, 517, 519, 909]
    ax = axs[1]
    w = 0.38
    ax.bar(xs - w / 2 - 0.01, g, w, color=GAIN, label="gain calls")
    ax.bar(xs + w / 2 + 0.01, l, w, color=LOSS, label="loss calls")
    ax.axvspan(-0.5, 1.5, color="#f2f2f2", zorder=0)
    ax.text(0.5, 102, "mostly noise", ha="center", fontsize=8, color=MUTED)
    ax.text(3, 102, "reliable", ha="center", fontsize=8, color=MUTED)
    ax.set_xticks(xs, cf)
    ax.set_xlim(-0.5, 4.5)
    ax.set_ylim(0, 122)
    ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_xlabel("cell fraction of the call (Purity column)", fontsize=9)
    ax.set_ylabel("calls confirmed by the array (%)", fontsize=9)
    ax.set_title("b  Calls in >= 30% of cells are right", fontsize=10, loc="left", weight="bold")
    ax.legend(fontsize=8, frameon=False, loc="upper right", ncol=2)
    style(ax)
    # c: setups, calls per sample
    setups = ["on-target\nonly", "+ 100 kb masked\n(earlier code)", "+ 50 kb unmasked\n(earlier code)"]
    tum, fib = [96, 99, 280], [88, 97, 186]
    lprec = [77, 80, 69]
    ax = axs[2]
    xs3 = np.arange(3)
    ax.bar(xs3 - w / 2 - 0.01, tum, w, color=AQUA, label="per tumor")
    ax.bar(xs3 + w / 2 + 0.01, fib, w, color="#9aa0a6", label="per fibroblast (normal)")
    for i, p in enumerate(lprec):
        ax.text(xs3[i], max(tum[i], fib[i]) + 8, f"loss calls\nconfirmed {p}%", ha="center", fontsize=7.5, color=INK)
    ax.set_xticks(xs3, setups)
    ax.set_ylim(0, 340)
    ax.set_ylabel("ClinCNV calls per sample", fontsize=9)
    ax.set_title("c  Off-target: masked 100 kb or none", fontsize=10, loc="left", weight="bold")
    ax.legend(fontsize=8, frameon=False, loc="upper left")
    style(ax)
    fig.savefig(os.path.join(out, "real_data_tumor_only_summary.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)


def advice_ploidy(r):
    """ClinCNV ploidy when the baseline test's advice is followed: the --triploid rerun if the test picked a 2/1
    reading, else the default run."""
    pick = r["advice"] if "advice" in r and isinstance(r["advice"], str) else r["best"]
    if pick.startswith("2/1"):
        return r["triploid"] if not np.isnan(r["triploid"]) else r["clincnv_default"] * 1.5
    return r["clincnv_default"]


def cls(p):
    return np.where(np.isnan(p), np.nan, np.where(p < 2.5, 0, np.where(p <= 3.5, 1, 2)))


def fig2(karyo, out):
    k = pd.read_csv(karyo, sep="\t")
    k["adv"] = k.apply(advice_ploidy, axis=1)
    tools = [("PLOIDY", "ABSOLUTE (CCLE SNP6)", MUTED), ("picnic", "PICNIC (Sanger SNP6)", MUTED),
             ("purecn_Broad", "PureCN (Broad WES)", MUTED), ("clincnv_default", "ClinCNV, default", ORANGE),
             ("adv", "ClinCNV, rerun with --triploid\nwhen the header advises it", BLUE)]
    fig, axs = plt.subplots(1, 5, figsize=(16, 3.7), sharey=True, gridspec_kw={"wspace": 0.08})
    kc = cls(k.kploidy.values)
    for ax, (col, lab, c) in zip(axs, tools):
        for lo, hi in ((1.5, 2.5), (2.5, 3.5), (3.5, 5.5)):
            ax.add_patch(plt.Rectangle((lo, lo), hi - lo, hi - lo, color="#eef6ee", zorder=0, lw=0))
        ax.plot([1.5, 5.5], [1.5, 5.5], color="#cccccc", lw=0.8, zorder=1)
        v = k[col].values.astype(float)
        ok = ~np.isnan(v)
        same = (cls(v) == kc)[ok]
        ax.scatter(k.kploidy.values[ok], v[ok], s=34, color=c, edgecolor="white", lw=1.2, zorder=3)
        ax.set_title(f"{lab}\nsame class as karyotype: {same.sum()}/{ok.sum()}", fontsize=9, loc="left")
        ax.set_xlim(1.5, 5.3)
        ax.set_ylim(1, 5.3)
        ax.set_xticks([2, 3, 4, 5])
        ax.set_xlabel("karyotype ploidy (modal number / 23)", fontsize=8)
        style(ax)
        ax.grid(False)
    axs[0].set_ylabel("ploidy estimated by the tool", fontsize=9)
    fig.text(0.125, -0.07, "Green squares: same ploidy class (below 2.5, 2.5-3.5, above 3.5). One dot per cell line "
             "with a karyotype (DSMZ catalogue, NCI-60 SKY).", fontsize=8, color=MUTED)
    fig.savefig(os.path.join(out, "real_data_tumor_only_ploidy_vs_karyotype.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)


def fig3(trip, out):
    t = pd.read_csv(trip, sep="\t")
    ref = t[["PLOIDY", "picnic", "purecn_Sanger", "purecn_Broad"]].median(axis=1)
    t = t.assign(ref=ref).sort_values("ref").reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(8, 4.2))
    for lo, hi in ((1.5, 2.5), (2.5, 3.5), (3.5, 4.6)):
        ax.add_patch(plt.Rectangle((lo, lo), hi - lo, hi - lo, color="#eef6ee", zorder=0, lw=0))
    ax.plot([1.5, 4.6], [1.5, 4.6], color="#cccccc", lw=0.8)
    xr = t.ref.values
    for x, a, b in zip(xr, t.default.values, t.triploid.values):
        ax.annotate("", (x, b), (x, a), arrowprops=dict(arrowstyle="-|>", color="#b0b0b0", lw=0.8, mutation_scale=7))
    # advised = ##Baseline likelihoods picked a 2/1 reading; the other reruns (near-triploid by ABSOLUTE or warned) are
    # drawn faded, as triangles
    pick = next(c for c in ("b6", "advice", "best") if c in t.columns)
    adv = t[pick].fillna("").astype(str).str.startswith("2/1").values
    for m, alpha, mk, sfx in ((adv, 1.0, "o", ""), (~adv, 0.35, "^", None)):
        ax.scatter(xr[m], t.default.values[m], s=30, marker=mk, color=ORANGE, alpha=alpha, edgecolor="white", lw=1,
                   zorder=3, label="default run" if sfx is not None else None)
        ax.scatter(xr[m], t.triploid.values[m], s=30, marker=mk, color=BLUE, alpha=alpha, edgecolor="white", lw=1,
                   zorder=3, label="rerun with --triploid" if sfx is not None else None)
    ax.scatter([], [], s=30, marker="o", color=MUTED, label=f"advised to rerun as triploid ({adv.sum()})")
    ax.scatter([], [], s=30, marker="^", color=MUTED, alpha=0.35, label=f"not advised ({(~adv).sum()})")
    ax.set_xlim(1.5, 4.6)
    ax.set_ylim(1.5, 4.6)
    ax.set_xlabel("ploidy by the other tools (median of ABSOLUTE, PICNIC and both PureCN runs)", fontsize=8.5)
    ax.set_ylabel("ClinCNV ploidy", fontsize=9)
    ax.set_title(f"--triploid moves near-triploid lines to the right ploidy ({len(t)} lines rerun)", fontsize=10, loc="left")
    ax.legend(fontsize=8, frameon=False, loc="upper left")
    style(ax)
    ax.grid(False)
    fig.savefig(os.path.join(out, "real_data_tumor_only_triploid_reruns.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)

def fig_purity(tumors, out):
    """Purity of each cell line with ABSOLUTE: ClinCNV's main clone against ABSOLUTE's purity, one dot per line.
    Many lines sit exactly at (1, 1), so the dots get a small jitter and that point is labelled with its count."""
    t = pd.read_csv(tumors, sep="\t")
    t = t[t.PURITY.notna() & t.clincnv_purity.notna()].reset_index(drop=True)
    rng = np.random.default_rng(1)
    jx, jy = rng.uniform(-0.004, 0.004, len(t)), rng.uniform(-0.004, 0.004, len(t))
    fig, ax = plt.subplots(figsize=(4.8, 4.6))
    ax.plot([0.65, 1.02], [0.65, 1.02], color="#cccccc", lw=0.8, zorder=1)
    ax.scatter(t.PURITY + jx, t.clincnv_purity + jy, s=22, color=BLUE, alpha=0.6, edgecolor="white", lw=0.6, zorder=3)
    n11 = ((t.PURITY >= 0.995) & (t.clincnv_purity >= 0.995)).sum()
    ax.annotate(f"{n11} cell lines at 1.0 / 1.0", (0.998, 0.995), (0.80, 0.955), fontsize=8, color=INK, va="center",
                arrowprops=dict(arrowstyle="-", color="#999999", lw=0.6))
    low = t[t.clincnv_purity < 0.88].sort_values("clincnv_purity", ascending=False)
    last = 9.0
    for r in low.itertuples():
        y = min(r.clincnv_purity, last - 0.013)
        last = y
        ax.text(min(r.PURITY, 0.982) - 0.008, y, r.cell_line, fontsize=7, color=MUTED, ha="right", va="center")
    ax.set_xlim(0.65, 1.02)
    ax.set_ylim(0.65, 1.02)
    ax.set_xlabel("purity by ABSOLUTE (SNP6 array)", fontsize=8.5)
    ax.set_ylabel("ClinCNV main clone (exome, tumor-only)", fontsize=8.5)
    ax.set_title(f"Purity of {len(t)} cell lines", fontsize=10, loc="left")
    style(ax)
    ax.grid(color=GRID, lw=0.6)
    fig.savefig(os.path.join(out, "real_data_tumor_only_purity.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)


def fig_header(header, out):
    """An example of the output header lines that advise a rerun, with the advice highlighted."""
    import textwrap
    lines = [l.rstrip("\n") for l in open(header) if l.strip()]
    keys = ("try to rerun with --triploid flag!", "consider rerunning with --triploid",
            "try to rerun with WGD flag!", "best: 2/1", "best: 2/1 at median")
    notes = {"##WGD evidence": "whole genome doubling hint: Bielski criterion, LOH fraction, ploidy\n"
                               "(here: not met, no WGD advice)",
             "##Triploid evidence": "the arms at the median coverage level look like 2/1\n(BAF at 1/3 and 2/3)",
             "##Baseline likelihoods": "the whole genome fits best with the median level read as 2/1"}
    wrapped = []
    for l in lines:
        name = next((k for k in notes if l.startswith(k)), None)
        wrapped.append((name, textwrap.wrap(l, 118)))
    total = sum(len(w) for _, w in wrapped) + 3 * len(wrapped)
    fig = plt.figure(figsize=(11, 0.19 * total + 0.4))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.axis("off")
    y = 1.0
    dy = 1.0 / (total + 1)
    for name, w in wrapped:
        ax.text(0.01, y - dy * 0.4, notes.get(name, ""), fontsize=8.5, color=BLUE, va="top", style="italic")
        y -= dy * 2.2
        for seg in w:
            hit = any(k in seg for k in keys)
            ax.text(0.01, y, seg, family="monospace", fontsize=7.6, va="top",
                    color=INK if not hit else "#000000",
                    bbox=dict(facecolor="#fff3c4", edgecolor="none", pad=1.2) if hit else None)
            y -= dy
        y -= dy * 0.8
    fig.savefig(os.path.join(out, "real_data_tumor_only_header_example.png"), dpi=150, bbox_inches="tight")
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--karyo", required=True)
    p.add_argument("--trip", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--tumors", help="per-tumor table with PURITY and clincnv_purity (tumor_only_report.py tables)")
    p.add_argument("--header-example", help="text file with the ##WGD evidence, ##Triploid evidence and ##Baseline likelihoods lines of one tumor")
    a = p.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    fig1(a.outdir)
    fig2(a.karyo, a.outdir)
    fig3(a.trip, a.outdir)
    if a.tumors:
        fig_purity(a.tumors, a.outdir)
    if a.header_example:
        fig_header(a.header_example, a.outdir)


if __name__ == "__main__":
    main()
