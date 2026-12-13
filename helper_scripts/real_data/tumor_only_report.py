#!/usr/bin/env python3
"""Per-tumor purity, ploidy and WGD of ClinCNV tumor-only calls vs CCLE ABSOLUTE, and
whole-genome plots of ClinCNV calls next to the SNP6 array segments.

ABSOLUTE values: cBioPortal datahub public/ccle_broad_2019/data_clinical_sample.txt
(PURITY, PLOIDY, GENOME_DOUBLINGS), estimated from the same SNP6 arrays as the truth segments.

    tumor_only_report.py tables --samples samples.tsv --calls run1 --absolute data_clinical_sample.txt \
        --per-sample score_per_sample.tsv --out tumors.tsv
    tumor_only_report.py plots  --samples samples.tsv --calls run1 --truth truth_hg38.tsv \
        --per-sample score_per_sample.tsv --ids S1,S2 --out fig.png --title "..."
"""
import argparse
import glob
import os
import re

import numpy as np
import pandas as pd

AUTO = ["chr" + str(i) for i in range(1, 23)]


def calls_file(d, sid):
    h = glob.glob(os.path.join(d, "**", f"{sid}_cnvs.tsv"), recursive=True)
    return h[0] if h else None


def read_calls(path):
    header, rows = [], []
    for l in open(path):
        if l.startswith("##"):
            header.append(l.rstrip("\n"))
        elif l.strip():
            rows.append(l.rstrip("\n").split("\t"))
    df = pd.DataFrame(rows[1:], columns=[h.lstrip("#") for h in rows[0]])
    for c in ("start", "end"):
        df[c] = df[c].astype(int)
    for c in ("CN_change", "Purity", "loglikelihood", "Major allele", "Minor allele"):
        df[c] = df[c].astype(float)
    return header, df


def wgd_fields(header):
    line = next((h for h in header if h.startswith("##WGD")), "")
    out = {"wgd_line": line}
    m = re.search(r"Bielski[^:]*:\s*([0-9.]+)\s*-\s*(met|not met)", line)
    out["bielski_frac"] = float(m.group(1)) if m else np.nan
    out["bielski_met"] = (m.group(2) == "met") if m else False
    m = re.search(r"LOH fraction:\s*([0-9.]+)", line)
    out["loh_frac"] = float(m.group(1)) if m else np.nan
    m = re.search(r"ploidy:\s*([0-9.]+)", line)
    out["clincnv_ploidy"] = float(m.group(1)) if m else np.nan
    out["says_doubled"] = "describe a genome-doubled" in line
    return out


def main_purity(df):
    """main clone = the highest-purity clone with >= 10 Mb of autosomal calls (cell lines: ~1)"""
    d = df[df["chr"].isin(AUTO)].copy()
    if not len(d):
        return np.nan
    d["len"] = d.end - d.start
    g = d.groupby("Purity").len.sum()
    return float(g[g >= 1e7].index.max()) if (g >= 1e7).any() else float(g.index.max())


def cmd_tables(a):
    s = pd.read_csv(a.samples, sep="\t")
    s = s[s.role == "tumor"]
    ab = pd.read_csv(a.absolute, sep="\t", comment="#")[["SAMPLE_ID", "PURITY", "PLOIDY", "GENOME_DOUBLINGS"]]
    ps = pd.read_csv(a.per_sample, sep="\t")
    rows = []
    for r in s.itertuples():
        p = calls_file(a.calls, r.sample_id)
        if not p:
            continue
        header, df = read_calls(p)
        row = {"sample": r.sample_id, "snp6_id": r.snp6_id, "cell_line": r.cell_line_name,
               "lineage": r.oncotree_lineage, "clincnv_purity": main_purity(df)}
        row.update({k: v for k, v in wgd_fields(header).items() if k != "wgd_line"})
        rows.append(row)
    t = pd.DataFrame(rows).merge(ab, left_on="snp6_id", right_on="SAMPLE_ID", how="left").drop(columns="SAMPLE_ID")
    t = t.merge(ps[["sample", "array_vs_clincnv_baseline"]], on="sample", how="left")
    # baseline check: the array level ClinCNV calls 2 copies vs the level of 2 copies implied by ABSOLUTE
    # ploidy (log2(2 / ploidy); SNP6 log2 is compressed, so only the side and rough size are compared)
    t["expected_offset"] = np.log2(2 / t.PLOIDY)
    t.to_csv(a.out, sep="\t", index=False)
    print(t.describe().round(2).to_string())


def cmd_plots(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fai = {}
    for l in open(a.fai):
        c, n = l.split()[:2]
        if c in AUTO:
            fai[c] = int(n)
    off, x = {}, 0
    for c in AUTO:
        off[c] = x
        x += fai[c]
    s = pd.read_csv(a.samples, sep="\t").set_index("sample_id")
    truth = pd.read_csv(a.truth, sep="\t")
    ps = pd.read_csv(a.per_sample, sep="\t").set_index("sample")
    ids = a.ids.split(",")
    fig, axes = plt.subplots(len(ids) * 2, 1, figsize=(14, 2.3 * len(ids)), sharex=True,
                             gridspec_kw={"height_ratios": [1, 1] * len(ids), "hspace": 0.3})
    for k, sid in enumerate(ids):
        ax1, ax2 = axes[2 * k], axes[2 * k + 1]
        t = truth[(truth["sample"] == sid) & truth.chr.isin(AUTO)]
        # truth 0 = median array level, shifted to the level ClinCNV calls 2 copies
        lt = t.log2 - np.median(np.repeat(t.log2.values, ((t.end - t.start) // 1e5 + 1).astype(int)))
        lt = lt - ps.loc[sid, "array_vs_clincnv_baseline"]
        for (c, st, en), v in zip(t[["chr", "start", "end"]].values, lt.values):
            col = "#c0392b" if v <= -0.2 else "#2471a3" if v >= 0.2 else "#7f8c8d"
            ax1.plot([off[c] + st, off[c] + en], [v, v], color=col, lw=2.2, solid_capstyle="butt")
        ax1.axhline(0, color="#bbb", lw=0.6)
        ax1.set_ylim(-1.6, 1.6)
        ax1.set_ylabel("array\nlog2", fontsize=8)
        name = s.loc[sid, "cell_line_name"]
        ax1.set_title(f"{name} ({s.loc[sid, 'oncotree_lineage']})", fontsize=9, loc="left", pad=2)
        _, df = read_calls(calls_file(a.calls, sid))
        df = df[df["chr"].isin(AUTO)]
        for r in df.itertuples():
            cn = r.CN_change
            col = "#c0392b" if cn < 2 else "#2471a3"
            alpha = 0.35 + 0.65 * min(1.0, r.Purity)
            ax2.plot([off[r.chr] + r.start, off[r.chr] + r.end], [min(cn, 6), min(cn, 6)], color=col, lw=2.2,
                     alpha=alpha, solid_capstyle="butt")
        ax2.axhline(2, color="#bbb", lw=0.6)
        ax2.set_ylim(-0.2, 6.2)
        ax2.set_ylabel("ClinCNV\nCN", fontsize=8)
        for ax in (ax1, ax2):
            for c in AUTO:
                ax.axvline(off[c], color="#ddd", lw=0.5)
            ax.tick_params(labelsize=7)
    axes[-1].set_xticks([off[c] + fai[c] / 2 for c in AUTO])
    axes[-1].set_xticklabels([c[3:] for c in AUTO], fontsize=7)
    axes[-1].set_xlim(0, x)
    fig.suptitle(a.title, fontsize=11, x=0.01, ha="left")
    fig.savefig(a.out, dpi=130, bbox_inches="tight")


def cmd_pertumor(a):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fai = {l.split()[0]: int(l.split()[1]) for l in open(a.fai) if l.split()[0] in AUTO}
    off, x = {}, 0
    for c in AUTO:
        off[c] = x
        x += fai[c]
    s = pd.read_csv(a.samples, sep="\t")
    normals = list(s[s.role == "normal"].sample_id)
    s = s.set_index("sample_id")
    truth = pd.read_csv(a.truth, sep="\t")
    ps = pd.read_csv(a.per_sample, sep="\t").set_index("sample")
    tum = pd.read_csv(a.tumors, sep="\t").set_index("sample") if a.tumors else None
    gcb = pd.read_csv(a.bed, sep="\t", header=None, usecols=[0, 1, 3], names=["chr", "start", "gc"])
    cov = pd.read_csv(a.cov, sep="\t")
    keep = cov.chr.isin(AUTO).values
    cov, gcb = cov[keep].reset_index(drop=True), gcb[keep].reset_index(drop=True)
    pos = np.array([off[c] for c in cov.chr]) + (cov.start.values + cov.end.values) // 2
    nm = cov[normals].values.astype(float)
    good = np.median(nm, axis=1) >= 20
    lnorm = np.log2(nm + 1) - np.log2(nm[good].sum(axis=0) / 1e7)
    ref = np.median(lnorm, axis=1)
    gc = np.round(gcb.gc.values, 2)
    os.makedirs(a.outdir, exist_ok=True)
    order = a.ids.split(",")
    for k, sid in enumerate(order):
        y = np.log2(cov[sid].values.astype(float) + 1) - np.log2(cov[sid].values[good].sum() / 1e7) - ref
        dfg = pd.DataFrame({"gc": gc[good], "y": y[good]}).groupby("gc").y.median()
        y = y - pd.Series(gc).map(dfg).fillna(0).values
        y = y[good]
        py = pos[good]
        shift = ps.loc[sid, "array_vs_clincnv_baseline"]
        _, df = read_calls(calls_file(a.calls, sid))
        df = df[df["chr"].isin(AUTO)]
        # exome ratio centred on the targets ClinCNV calls 2 copies
        called = np.zeros(len(py), bool)
        cpos = [(off[r.chr] + r.start, off[r.chr] + r.end) for r in df.itertuples()]
        for st, en in cpos:
            called |= (py >= st) & (py < en)
        y = y - np.median(y[~called]) if (~called).sum() > 1000 else y - np.median(y)
        baf = pd.read_csv(os.path.join(a.baf, sid + ".tsv"), sep="\t", header=None,
                          names=["chr", "s", "e", "id", "f", "d"])
        baf = baf[baf.chr.isin(AUTO) & (baf.d >= 20)]
        # sites heterozygous in the population sense: drop clear homozygous sites
        baf = baf[(baf.f > 0.05) & (baf.f < 0.95)]
        bpos = np.array([off[c] for c in baf.chr]) + baf.s.values
        t = truth[(truth["sample"] == sid) & truth.chr.isin(AUTO)]
        lt = t.log2 - np.median(np.repeat(t.log2.values, ((t.end - t.start) // 1e5 + 1).astype(int))) - shift
        fig, ax = plt.subplots(3, 1, figsize=(15, 6.2), sharex=True,
                               gridspec_kw={"height_ratios": [1, 1.6, 1], "hspace": 0.12})
        for (c, st, en), v in zip(t[["chr", "start", "end"]].values, lt.values):
            col = "#c0392b" if v <= -0.2 else "#2471a3" if v >= 0.2 else "#7f8c8d"
            ax[0].plot([off[c] + st, off[c] + en], [v, v], color=col, lw=2.2, solid_capstyle="butt")
        ax[0].axhline(0, color="#999", lw=0.6)
        ax[0].set_ylim(-1.8, 1.8)
        ax[0].set_ylabel("SNP6 array\nlog2 ratio", fontsize=8)
        ax[1].scatter(py, np.clip(y, -2.4, 2.4), s=0.6, c="#9aa0a6", alpha=0.25, lw=0, rasterized=True)
        for r in df.itertuples():
            lv = np.log2(max(r.CN_change, 0.05) / 2)
            col = "#c0392b" if r.CN_change < 2 else "#2471a3"
            ax[1].plot([off[r.chr] + r.start, off[r.chr] + r.end], [max(lv, -2.4)] * 2, color=col, lw=2.4,
                       alpha=0.35 + 0.65 * min(1.0, r.Purity), solid_capstyle="butt")
        ax[1].axhline(0, color="#999", lw=0.6)
        ax[1].set_ylim(-2.5, 2.5)
        ax[1].set_ylabel("exome coverage\nlog2 ratio + ClinCNV", fontsize=8)
        ax[2].scatter(bpos, baf.f.values, s=0.6, c="#6c5b7b", alpha=0.25, lw=0, rasterized=True)
        ax[2].set_ylim(0, 1)
        ax[2].set_ylabel("tumor BAF\n(common SNPs)", fontsize=8)
        for aa in ax:
            for c in AUTO:
                aa.axvline(off[c], color="#ddd", lw=0.5)
            aa.tick_params(labelsize=7)
        ax[2].set_xticks([off[c] + fai[c] / 2 for c in AUTO])
        ax[2].set_xticklabels([c[3:] for c in AUTO], fontsize=7)
        ax[2].set_xlim(0, x)
        r = ps.loc[sid]
        info = (f"{s.loc[sid, 'cell_line_name']} ({s.loc[sid, 'oncotree_lineage']})   "
                f"gains found {r.gain_raw_target_recall:.0%}, losses found {r.loss_raw_target_recall:.0%}, "
                f"gain calls confirmed {r.gain_target_precision:.0%}, loss calls confirmed {r.loss_target_precision:.0%}")
        if tum is not None and sid in tum.index:
            tt = tum.loc[sid]
            info += (f"   ABSOLUTE ploidy {tt.PLOIDY:.2f}, ClinCNV clonal ploidy {tt.pl_main:.2f}, "
                     f"genome doublings {tt.GENOME_DOUBLINGS:.0f}")
        ax[0].set_title(info, fontsize=8.5, loc="left")
        fig.savefig(os.path.join(a.outdir, f"{k + 1:03d}_{sid}.png"), dpi=a.dpi, bbox_inches="tight")
        plt.close(fig)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest="cmd", required=True)
    x = sp.add_parser("tables")
    for o in ("--samples", "--calls", "--absolute", "--per-sample", "--out"):
        x.add_argument(o, required=True)
    x = sp.add_parser("plots")
    for o in ("--samples", "--calls", "--truth", "--per-sample", "--ids", "--out", "--fai"):
        x.add_argument(o, required=True)
    x.add_argument("--title", default="")
    x = sp.add_parser("pertumor")
    for o in ("--samples", "--calls", "--truth", "--per-sample", "--ids", "--outdir", "--fai", "--cov", "--bed", "--baf"):
        x.add_argument(o, required=True)
    x.add_argument("--tumors", help="table with PLOIDY, pl_main, GENOME_DOUBLINGS")
    x.add_argument("--dpi", type=int, default=90)
    a = p.parse_args()
    {"tables": cmd_tables, "plots": cmd_plots, "pertumor": cmd_pertumor}[a.cmd](a)


if __name__ == "__main__":
    main()
