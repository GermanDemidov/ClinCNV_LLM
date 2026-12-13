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
    a = p.parse_args()
    {"tables": cmd_tables, "plots": cmd_plots}[a.cmd](a)


if __name__ == "__main__":
    main()
