#!/usr/bin/env python3
"""Summary figures of the real-data tumor-only report (doc/benchmark/real_data_tumor_only_test.md).

fig1: what to expect - (a) CNAs found by size, (b) calls confirmed by cell fraction, (c) off-target setups
      (numbers from the score tables of score_tumor_only.py, on-target run unless stated)
fig2: ploidy of the 36 karyotyped lines, every tool against the karyotype
fig3: --triploid reruns against the consensus of the other tools
fig1 also gets panel d, purity of every cell line (--tumors), and e, the header lines of one tumor (--header-example)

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


def fig1(out, tumors=None, header=None):
    """Summary figure: a-c on top (CNAs by size, calls by cell fraction, setups), d purity and e header below."""
    fig = plt.figure(figsize=(15, 9.6))
    gs = fig.add_gridspec(2, 6, wspace=1.1, hspace=0.42, height_ratios=[1, 1.05])
    axs = [fig.add_subplot(gs[0, 0:2]), fig.add_subplot(gs[0, 2:4]), fig.add_subplot(gs[0, 4:6])]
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
    # c: setups, gain and loss calls per sample (autosomes, no copy-neutral LOH), split by germline_like_calls.py:
    # tumor calls confirmed by the array and not likely germline (somatic), likely germline (in loci called in >= 2
    # fibroblast lines), not confirmed; fibroblast calls likely germline and the rest (none confirmed: flat arrays)
    setups = ["on-target\nonly", "+ 100 kb\nmasked", "+ 50 kb\nunmasked"]
    t_som, t_germ, t_unc = np.array([74, 75, 204]), np.array([3, 4, 8]), np.array([18, 20, 69])
    f_germ, f_rest = np.array([8, 8, 22]), np.array([39, 56, 131])
    cnas = [47, 47, 47]  # array CNAs of 10+ targets found per tumor (score_tumor_only.py event recall)
    GERM = "#8e7cc3"
    ax = axs[2]
    xs3 = np.arange(3)
    xt, xf = xs3 - w / 2 - 0.01, xs3 + w / 2 + 0.01
    ax.bar(xt, t_som, w, color=AQUA, label="tumor: confirmed by the array, somatic")
    ax.bar(xt, t_germ, w, bottom=t_som, color=GERM, label="likely germline (recurrent in fibroblasts)")
    ax.bar(xt, t_unc, w, bottom=t_som + t_germ, color="#a6e6d6", label="tumor: not confirmed")
    ax.bar(xf, f_germ, w, color=GERM)
    ax.bar(xf, f_rest, w, bottom=f_germ, color="#d7dadd", label="fibroblast: other calls (flat array)")
    for i in range(3):
        ax.text(xt[i], t_som[i] / 2, f"{t_som[i]}\ncalls\non\n{cnas[i]}\nCNAs", ha="center", va="center",
                fontsize=7, color="white", weight="bold")
    ax.set_xticks(xs3, setups)
    ax.set_ylim(0, 380)
    ax.set_ylabel("ClinCNV gain and loss calls per sample", fontsize=9)
    ax.set_title("c  Off-target: masked 100 kb or none", fontsize=10, loc="left", weight="bold")
    ax.legend(fontsize=7.5, frameon=False, loc="upper left")
    style(ax)
    if tumors:
        purity_panel(fig.add_subplot(gs[1, 0:2]), tumors)
    if header:
        header_panel(fig.add_subplot(gs[1, 2:6]), header)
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

def purity_panel(ax, tumors):
    """d: ClinCNV's main clone against ABSOLUTE's purity, one dot per cell line (jittered: many sit at 1.0 / 1.0)."""
    t = pd.read_csv(tumors, sep="\t")
    t = t[t.PURITY.notna() & t.clincnv_purity.notna()].reset_index(drop=True)
    rng = np.random.default_rng(1)
    jx, jy = rng.uniform(-0.004, 0.004, len(t)), rng.uniform(-0.004, 0.004, len(t))
    ax.plot([0.65, 1.02], [0.65, 1.02], color="#cccccc", lw=0.8, zorder=1)
    ax.scatter(t.PURITY + jx, t.clincnv_purity + jy, s=22, color=BLUE, alpha=0.6, edgecolor="white", lw=0.6, zorder=3)
    n11 = ((t.PURITY >= 0.995) & (t.clincnv_purity >= 0.995)).sum()
    ax.annotate(f"{n11} cell lines at 1.0 / 1.0", (0.998, 0.995), (0.78, 0.955), fontsize=8, color=INK, va="center",
                arrowprops=dict(arrowstyle="-", color="#999999", lw=0.6))
    low = t[t.clincnv_purity < 0.88].sort_values("clincnv_purity", ascending=False)
    last = 9.0
    for r in low.itertuples():
        y = min(r.clincnv_purity, last - 0.014)
        last = y
        ax.text(min(r.PURITY, 0.982) - 0.008, y, r.cell_line, fontsize=7, color=MUTED, ha="right", va="center")
    ax.set_xlim(0.65, 1.02)
    ax.set_ylim(0.65, 1.02)
    ax.set_xlabel("purity by ABSOLUTE (SNP6 array)", fontsize=9)
    ax.set_ylabel("ClinCNV main clone (exome, tumor-only)", fontsize=9)
    ax.set_title(f"d  Purity is right ({len(t)} cell lines)", fontsize=10, loc="left", weight="bold")
    style(ax)
    ax.grid(color=GRID, lw=0.6)


def header_panel(ax, header):
    """e: the header lines of one tumor that advise a rerun; only ClinCNV's advice is highlighted."""
    import textwrap
    lines = [l.rstrip("\n") for l in open(header) if l.strip()]
    marks = ("best: ", "a triploid (2/1) baseline is suspected", "whole genome duplication is suspected")
    notes = {"##WGD evidence": "whole genome doubling hint (here not met: no advice)",
             "##Triploid evidence": "the arms at the median coverage level look like 2/1 (BAF at 1/3 and 2/3)",
             "##Baseline likelihoods": "how well the whole genome fits with each reading of the baseline"}
    width = 96
    ax.axis("off")
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    rows = []
    for l in lines:
        name = next((k for k in notes if l.startswith(k)), None)
        start = min([l.find(m) for m in marks if m in l] or [len(l)])
        rows.append(("note", notes.get(name, ""), None))
        pos = 0
        for seg in textwrap.wrap(l, width, drop_whitespace=False):
            rows.append(("code", seg, (max(start - pos, 0), len(seg)) if start < pos + len(seg) else None))
            pos += len(seg)
        rows.append(("gap", "", None))
    dy = 1.0 / (len(rows) + 1)
    fig = ax.figure
    fig.canvas.draw()
    probe = ax.text(0, 0, "M" * 40, family="monospace", fontsize=7.3)
    bb = probe.get_window_extent().transformed(ax.transAxes.inverted())
    cw = bb.width / 40
    probe.remove()
    y = 1.0
    for kind, txt, hl in rows:
        if kind == "note":
            ax.text(0, y, txt, fontsize=8, color=BLUE, style="italic", va="top")
        elif kind == "code":
            if hl:
                a, b = hl
                ax.add_patch(plt.Rectangle((a * cw, y - dy * 0.95), (b - a) * cw, dy * 0.95, color="#ffe08a",
                                           lw=0, zorder=0))
            ax.text(0, y, txt, family="monospace", fontsize=7.3, va="top", color=INK, zorder=2)
        y -= dy * (0.6 if kind == "gap" else 1)
    ax.set_title("e  Read the header: ClinCNV advises a rerun (KYSE-30, near-triploid)", fontsize=10, loc="left",
                 weight="bold")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--karyo", required=True)
    p.add_argument("--trip", required=True)
    p.add_argument("--outdir", required=True)
    p.add_argument("--tumors", help="per-tumor table with PURITY and clincnv_purity (tumor_only_report.py tables)")
    p.add_argument("--header-example", help="text file with the ##WGD evidence, ##Triploid evidence and ##Baseline likelihoods lines of one tumor")
    a = p.parse_args()
    os.makedirs(a.outdir, exist_ok=True)
    fig1(a.outdir, a.tumors, a.header_example)
    fig2(a.karyo, a.outdir)
    fig3(a.trip, a.outdir)


if __name__ == "__main__":
    main()
