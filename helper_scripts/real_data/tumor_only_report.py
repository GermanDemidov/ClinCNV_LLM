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


def array_allele_specific(seg, probes, ploidy, purity=1.0, het_ref=None):
    """ASCAT-like allele-specific copy number of array segments with purity and ploidy fixed (ABSOLUTE):
    total CN n from the segment's median log R ratio, n = (psi_bar * 2^((LRR - c) / gamma) - 2 (1 - rho)) / rho,
    with gamma and the centre c chosen so that the CNs are closest to whole numbers while their length-weighted
    mean equals the ploidy; minor CN from the median |BAF - 0.5| of the segment's heterozygous-looking SNPs
    (0.1 < BAF < 0.9), or 0 when such SNPs are rarer than 30% of het_ref (LOH)."""
    seg = seg.copy()
    psi_bar = 2 * (1 - purity) + purity * ploidy
    meds, devs, hetf, nprobe = [], [], [], []
    for r in seg.itertuples():
        pr = probes[(probes.chr == r.chr) & (probes.pos38 >= r.start) & (probes.pos38 < r.end)]
        meds.append(pr.lrr.median() if len(pr) else np.nan)
        snp = pr[pr.is_snp]
        het = snp[(snp.baf > 0.1) & (snp.baf < 0.9)]
        hetf.append(len(het) / max(len(snp), 1))
        devs.append(float(np.median(np.abs(het.baf - 0.5))) if len(het) >= 10 else np.nan)
        nprobe.append(len(pr))
    seg["lrr"], seg["dev"], seg["hetfrac"], seg["nprobe"] = meds, devs, hetf, nprobe
    seg = seg[seg.nprobe >= 10].copy()
    w = (seg.end - seg.start).values.astype(float)
    m = seg.lrr.values
    if het_ref is None:
        het_ref = np.average(seg.hetfrac, weights=w)

    def ncn(c, g):
        return (psi_bar * 2 ** ((m - c) / g) - 2 * (1 - purity)) / purity

    best = None
    for g in np.arange(0.35, 1.05, 0.05):
        lo, hi = m.min() - 3, m.max() + 3
        for _ in range(60):  # mean CN decreases with c
            c = (lo + hi) / 2
            if np.average(ncn(c, g), weights=w) > ploidy:
                lo = c
            else:
                hi = c
        n = ncn(c, g)
        err = np.average(np.abs(n - np.round(n)), weights=w)
        if best is None or err < best[0]:
            best = (err, g, c)
    _, g, c = best
    n = np.clip(ncn(c, g), 0, None)
    nt = np.round(n)
    loh = (seg.hetfrac.values < 0.3 * het_ref) | np.isnan(seg.dev.values)
    minor = np.where(loh, 0, np.round(np.clip(0.5 - np.nan_to_num(seg.dev.values), 0, 0.5) * nt))
    seg["cn_total"], seg["nMinor"] = nt, minor
    seg["nMajor"] = nt - minor
    seg.attrs["gamma"], seg.attrs["fit_error"] = g, best[0]
    return seg


def call_colour(kind, p):
    """IGV .seg colours, as in ClinCNV's tracks: gains blue, losses red, copy-neutral LOH grey; darker = larger
    cell fraction (clonality) p."""
    import matplotlib.pyplot as plt
    cmap = {"gain": plt.cm.Blues, "loss": plt.cm.Reds, "loh": plt.cm.Greys}[kind]
    return cmap(0.3 + 0.7 * min(1.0, max(0.0, p)))


def draw_raw_cn(axis, py, y, called, df, base, off):
    """Coverage of one tumor as raw copy number (2 x ratio to the regions outside calls, not corrected for ploidy) and
    the calls at the raw levels they predict: a CNA with major/minor allele M/m in a fraction p of the cells, on a
    baseline B1/B2 (total B), sits at 2 ((1 - p) B + p (M + m)) / B, its alleles at 2 ((1 - p) Bi + p M) / B and
    2 ((1 - p) Bj + p m) / B. Thick line: total, thin: major allele, dashed: minor allele; colour: gain blue,
    loss red, copy-neutral LOH grey, darker for larger clonality p."""
    bt = float(sum(base))
    yc = y - (np.median(y[~called]) if (~called).sum() > 1000 else np.median(y))
    axis.scatter(py, np.clip(2 * 2 ** yc, 0, 6.2), s=0.6, c="#9aa0a6", alpha=0.25, lw=0, rasterized=True)
    for lv in sorted(set([2.0, 2 * base[0] / bt, 2 * base[1] / bt])):
        axis.axhline(lv, color="#bbb", lw=0.7, zorder=0)
    for r in df.itertuples():
        p = min(1.0, max(0.0, r.Purity))
        st, en = off[r.chr] + r.start, off[r.chr] + r.end
        hi, lo = max(r._6, r._7), min(r._6, r._7)
        col = call_colour("gain" if hi + lo > bt else "loss" if hi + lo < bt else "loh", p)
        tot = 2 * ((1 - p) * bt + p * (hi + lo)) / bt
        mj = 2 * ((1 - p) * max(base) + p * hi) / bt
        mn = 2 * ((1 - p) * min(base) + p * lo) / bt
        axis.plot([st, en], [min(tot, 6.1)] * 2, color=col, lw=3.0, solid_capstyle="butt", zorder=3)
        axis.plot([st, en], [min(mj, 6.1)] * 2, color=col, lw=1.3, solid_capstyle="butt", zorder=3)
        axis.plot([st, en], [min(mn, 6.1)] * 2, color=col, lw=1.3, ls=(0, (2, 1.5)), zorder=3)
    axis.set_ylim(-0.2, 6.3)
    axis.set_yticks([0, 1, 2, 3, 4, 5, 6])


def clonality_scale(fig, last):
    """Small colour scales and a line key under the last panel, so the panels keep their alignment."""
    import matplotlib as mpl
    from matplotlib.colors import ListedColormap
    fig.canvas.draw()
    pos = last.get_position()
    for i, (kind, lab) in enumerate((("gain", "gain"), ("loss", "loss"), ("loh", "copy-neutral LOH"))):
        cax = fig.add_axes([pos.x1 - 0.2, pos.y0 - 0.04 - 0.011 * i, 0.2, 0.007])
        cm = ListedColormap([call_colour(kind, v) for v in np.linspace(0, 1, 64)])
        cb = fig.colorbar(mpl.cm.ScalarMappable(norm=mpl.colors.Normalize(0, 1), cmap=cm), cax=cax, orientation="horizontal")
        cb.set_ticks([0, 0.25, 0.5, 0.75, 1] if i == 2 else [])
        cb.ax.tick_params(labelsize=7, length=2, pad=1)
        fig.text(pos.x1 - 0.205, pos.y0 - 0.0365 - 0.011 * i, lab, fontsize=7, ha="right", va="center")
        if i == 2:
            cb.set_label("clonality of the ClinCNV call (fraction of cells)", fontsize=7, labelpad=1)
    fig.text(pos.x0, pos.y0 - 0.047, "ClinCNV calls at raw copy number: thick line = total, thin = major allele, "
             "dashed = minor allele; grey lines = baseline levels", fontsize=7, va="center")


def cmd_fig4(a):
    """One page per tumor, after Fig 4 of the ClinCNV somatic preprint: the array (log R ratio, BAF,
    allele-specific copy number) above the exome (coverage, BAF, ClinCNV allele-specific copy number)."""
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
    gsm = pd.read_csv(a.gsm, sep="\t").dropna(subset=["gsm"]).set_index("sample_id").gsm.to_dict()
    s = s.set_index("sample_id")
    truth = pd.read_csv(a.truth, sep="\t")
    ps = pd.read_csv(a.per_sample, sep="\t").set_index("sample")
    tum = pd.read_csv(a.tumors, sep="\t").set_index("sample")
    pmap = pd.read_csv(a.probes, sep="\t")
    gcb = pd.read_csv(a.bed, sep="\t", header=None, usecols=[0, 1, 3], names=["chr", "start", "gc"])
    cov = pd.read_csv(a.cov, sep="\t")
    keep = cov.chr.isin(AUTO).values
    cov, gcb = cov[keep].reset_index(drop=True), gcb[keep].reset_index(drop=True)
    pos = np.array([off[c] for c in cov.chr]) + (cov.start.values + cov.end.values) // 2
    nm = cov[normals].values.astype(float)
    good = np.median(nm, axis=1) >= 20
    ref = np.median(np.log2(nm + 1) - np.log2(nm[good].sum(axis=0) / 1e7), axis=1)
    gc = np.round(gcb.gc.values, 2)
    os.makedirs(a.outdir, exist_ok=True)
    rows = []
    rng = np.random.default_rng(1)
    alt = pd.read_csv(a.alt_ploidy, sep="\t").set_index("sample") if a.alt_ploidy else None
    xseg = pd.read_csv(a.extra_segments, sep="\t") if a.extra_segments else None
    for k, sid in enumerate(a.ids.split(",")):
        if sid not in gsm or not os.path.exists(os.path.join(a.arrays, gsm[sid] + ".tsv.gz")):
            continue
        tt = tum.loc[sid]
        pr = pd.read_csv(os.path.join(a.arrays, gsm[sid] + ".tsv.gz"), sep="\t")
        pr = pr.merge(pmap, on="id")
        pr["chr"] = pr.chr_y if "chr_y" in pr else pr.chr
        pr = pr[pr.chr.isin(AUTO)]
        pr["is_snp"] = pr.id.str.startswith("SNP")
        seg = truth[(truth["sample"] == sid) & truth.chr.isin(AUTO)][["chr", "start", "end"]]
        aseg = array_allele_specific(seg, pr, tt.PLOIDY, min(1.0, tt.PURITY))
        # optional: the same array segments read at a second tool's ploidy (e.g. Sanger), and a second ClinCNV run
        alt_seg = None
        if alt is not None and sid in alt.index and not np.isnan(alt.loc[sid, "ploidy"]):
            alt_seg = array_allele_specific(seg, pr, float(alt.loc[sid, "ploidy"]), min(1.0, tt.PURITY))
        extra = []
        if xseg is not None:
            for lab, xs in xseg[xseg["sample"] == sid].groupby("label", sort=False):
                extra.append((lab, xs))
        df2 = None
        if a.calls2 and calls_file(a.calls2, sid) and os.path.exists(calls_file(a.calls2, sid)):
            _, df2 = read_calls(calls_file(a.calls2, sid))
            df2 = df2[df2["chr"].isin(AUTO)]
        # exome
        y = np.log2(cov[sid].values.astype(float) + 1) - np.log2(cov[sid].values[good].sum() / 1e7) - ref
        dfg = pd.DataFrame({"gc": gc[good], "y": y[good]}).groupby("gc").y.median()
        y = (y - pd.Series(gc).map(dfg).fillna(0).values)[good]
        py = pos[good]
        _, df = read_calls(calls_file(a.calls, sid))
        df = df[df["chr"].isin(AUTO)]
        called = np.zeros(len(py), bool)
        for r in df.itertuples():
            called |= (py >= off[r.chr] + r.start) & (py < off[r.chr] + r.end)
        y = y - np.median(y[~called]) if (~called).sum() > 1000 else y - np.median(y)
        baf = pd.read_csv(os.path.join(a.baf, sid + ".tsv"), sep="\t", header=None, names=["chr", "s", "e", "id", "f", "d"])
        baf = baf[baf.chr.isin(AUTO) & (baf.d >= 20)]
        baf = baf[(baf.f > 0.03) & (baf.f < 0.97)]
        bpos = np.array([off[c] for c in baf.chr]) + baf.s.values
        apos = np.array([off[c] for c in pr.chr]) + pr.pos38.values
        sub = rng.random(len(pr)) < min(1.0, 250000 / max(len(pr), 1))
        snp = pr.is_snp.values & (pr.baf.values > 0.03) & (pr.baf.values < 0.97)

        panels = [("lrr", 1.2), ("baf", 1), ("acn", 0.9)] + ([("acn2", 0.9)] if alt_seg is not None else []) + \
                 [(f"x{i}", 0.9) for i in range(len(extra))] + \
                 [("cov", 1.5), ("ebaf", 1)] + ([("ccn2", 0.9)] if df2 is not None else [])
        fig, axs = plt.subplots(len(panels), 1, figsize=(15, 11 + 1.6 * (len(panels) - 5.7)), sharex=True,
                                gridspec_kw={"height_ratios": [h for _, h in panels], "hspace": 0.12})
        ax = dict(zip([n for n, _ in panels], axs))
        ax.update({0: ax["lrr"], 1: ax["baf"], 2: ax["acn"], 3: ax["cov"], 4: ax["ebaf"]})
        ax[0].scatter(apos[sub], np.clip(pr.lrr.values[sub], -2, 2), s=0.4, c="#9aa0a6", alpha=0.2, lw=0, rasterized=True)
        for r in aseg.itertuples():
            ax[0].plot([off[r.chr] + r.start, off[r.chr] + r.end], [np.clip(r.lrr, -2, 2)] * 2, color="#7d3c98", lw=1.8,
                       solid_capstyle="butt")
        ax[0].set_ylim(-2.1, 2.1)
        ax[0].set_ylabel("array\nlog R ratio", fontsize=8)
        ax[1].scatter(apos[snp], pr.baf.values[snp], s=0.4, c="#6c5b7b", alpha=0.15, lw=0, rasterized=True)
        ax[1].set_ylim(0, 1)
        ax[1].set_ylabel("array BAF", fontsize=8)
        for r in aseg.itertuples():
            st, en = off[r.chr] + r.start, off[r.chr] + r.end
            ax[2].plot([st, en], [min(r.nMajor, 6) + 0.06] * 2, color="#c0392b", lw=2.4, solid_capstyle="butt")
            ax[2].plot([st, en], [min(r.nMinor, 6) - 0.06] * 2, color="#27ae60", lw=2.4, solid_capstyle="butt")
        ax[2].set_ylim(-0.4, 6.4)
        ax[2].set_ylabel("array CN\nmajor / minor" + ("\nat ABSOLUTE\nploidy" if alt_seg is not None else ""), fontsize=8)
        if alt_seg is not None:
            for r in alt_seg.itertuples():
                st, en = off[r.chr] + r.start, off[r.chr] + r.end
                ax["acn2"].plot([st, en], [min(r.nMajor, 6) + 0.06] * 2, color="#c0392b", lw=2.4, solid_capstyle="butt")
                ax["acn2"].plot([st, en], [min(r.nMinor, 6) - 0.06] * 2, color="#27ae60", lw=2.4, solid_capstyle="butt")
            ax["acn2"].set_ylim(-0.4, 6.4)
            ax["acn2"].set_ylabel(f"array CN\nat {a.alt_label}\nploidy {float(alt.loc[sid, 'ploidy']):.2f}", fontsize=8)
        # exome coverage as raw copy number (median of the regions outside calls = 2, not corrected for ploidy), as in
        # the ClinCNV IGV tracks, with ClinCNV's allele decomposition at the same raw levels, coloured by clonality
        draw_raw_cn(ax[3], py, y, called, df, (1, 1), off)
        ax[3].set_ylabel("exome coverage,\nraw copy number\n+ ClinCNV calls", fontsize=8)
        ax[4].scatter(bpos, baf.f.values, s=0.6, c="#6c5b7b", alpha=0.2, lw=0, rasterized=True)
        ax[4].set_ylim(0, 1)
        ax[4].set_ylabel("exome BAF", fontsize=8)
        for i, (lab, xs) in enumerate(extra):
            for r in xs.itertuples():
                st, en = off[r.chr] + r.start, off[r.chr] + r.end
                tot = min(r.total, 6)
                if np.isnan(r.minor):
                    ax[f"x{i}"].plot([st, en], [tot] * 2, color="#555", lw=2.4, solid_capstyle="butt")
                else:
                    ax[f"x{i}"].plot([st, en], [min(r.total - r.minor, 6) + 0.06] * 2, color="#c0392b", lw=2.4, solid_capstyle="butt")
                    ax[f"x{i}"].plot([st, en], [min(r.minor, 6) - 0.06] * 2, color="#27ae60", lw=2.4, solid_capstyle="butt")
            ax[f"x{i}"].set_ylim(-0.4, 6.4)
            ax[f"x{i}"].set_ylabel(lab, fontsize=8)
        if df2 is not None:
            called2 = np.zeros(len(py), bool)
            for r in df2.itertuples():
                called2 |= (py >= off[r.chr] + r.start) & (py < off[r.chr] + r.end)
            draw_raw_cn(ax["ccn2"], py, y, called2, df2, (1, 1) if a.calls2_default == "1/1" else (2, 1), off)
            ax["ccn2"].set_ylabel(f"exome coverage,\nraw copy number\n+ ClinCNV calls\n{a.calls2_label}", fontsize=8)
        last = axs[-1]
        for aa in axs:
            for c in AUTO:
                aa.axvline(off[c], color="#ddd", lw=0.5)
            aa.tick_params(labelsize=7)
        last.set_xticks([off[c] + fai[c] / 2 for c in AUTO])
        last.set_xticklabels([c[3:] for c in AUTO], fontsize=7)
        last.set_xlim(0, x)
        clonality_scale(fig, last)
        r = ps.loc[sid]
        ax[0].set_title(f"{s.loc[sid, 'cell_line_name']} ({s.loc[sid, 'oncotree_lineage']})   "
                        f"ABSOLUTE: purity {tt.PURITY:.2f}, ploidy {tt.PLOIDY:.2f}, genome doublings {tt.GENOME_DOUBLINGS:.0f}   |   "
                        f"ClinCNV: main clone {tt.clincnv_purity:.2f}, clonal ploidy {tt.pl_main:.2f}   |   "
                        f"gains found {r.gain_raw_target_recall:.0%}, losses found {r.loss_raw_target_recall:.0%}, "
                        f"gain calls confirmed {r.gain_target_precision:.0%}, loss calls confirmed {r.loss_target_precision:.0%}"
                        + (f"\n{alt.loc[sid, 'note']}" if alt is not None and "note" in alt.columns and sid in alt.index
                           and isinstance(alt.loc[sid, "note"], str) else ""),
                        fontsize=8.5, loc="left")
        fig.text(0.005, 0.73, "SNP6 array", rotation=90, fontsize=10, weight="bold", va="center")
        fig.text(0.005, 0.27, "exome, ClinCNV", rotation=90, fontsize=10, weight="bold", va="center")
        fig.savefig(os.path.join(a.outdir, f"{k + 1:03d}_{sid}.png"), dpi=a.dpi, bbox_inches="tight")
        plt.close(fig)
        # agreement of allele-specific states, per target, ClinCNV clonal calls vs array
        tg = pd.DataFrame({"chr": cov.chr.values[good], "mid": ((cov.start + cov.end) // 2).values[good]})
        st_arr = np.full((len(tg), 2), np.nan)
        for rr in aseg.itertuples():
            ii = np.where((tg.chr.values == rr.chr) & (tg.mid.values >= rr.start) & (tg.mid.values < rr.end))[0]
            st_arr[ii] = (rr.nMajor, rr.nMinor)
        st_cl = np.tile([1.0, 1.0], (len(tg), 1))
        for rr in df[df.Purity >= 0.8 * df.Purity.max()].itertuples() if len(df) else []:
            ii = np.where((tg.chr.values == rr.chr) & (tg.mid.values >= rr.start) & (tg.mid.values < rr.end))[0]
            st_cl[ii] = (rr._6, rr._7)
        ok = ~np.isnan(st_arr[:, 0])
        tot_same = np.mean((st_arr[ok].sum(1) == st_cl[ok].sum(1)))
        as_same = np.mean((st_arr[ok] == st_cl[ok]).all(1))
        rel_same = np.mean(np.sign(st_arr[ok].sum(1) - np.median(st_arr[ok].sum(1))) ==
                           np.sign(st_cl[ok].sum(1) - np.median(st_cl[ok].sum(1))))
        loh_same = np.mean((st_arr[ok, 1] == 0) == (st_cl[ok, 1] == 0))
        rows.append((sid, s.loc[sid, "cell_line_name"], tt.PLOIDY, aseg.attrs["gamma"], aseg.attrs["fit_error"],
                     tot_same, as_same, loh_same, rel_same))
    pd.DataFrame(rows, columns=["sample", "cell_line", "absolute_ploidy", "array_gamma", "array_fit_error",
                                "same_total_cn", "same_major_minor", "same_loh", "same_relative_direction"]).to_csv(
        os.path.join(a.outdir, "allele_specific_agreement.tsv"), sep="\t", index=False)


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
    x = sp.add_parser("fig4")
    for o in ("--samples", "--calls", "--truth", "--per-sample", "--ids", "--outdir", "--fai", "--cov", "--bed", "--baf",
              "--tumors", "--gsm", "--arrays", "--probes"):
        x.add_argument(o, required=True)
    x.add_argument("--dpi", type=int, default=90)
    x.add_argument("--alt-ploidy", help="table with columns sample, ploidy: adds the array fit at that ploidy (e.g. Sanger)")
    x.add_argument("--alt-label", default="Sanger")
    x.add_argument("--extra-segments", help="table sample, label, chr, start, end, total, minor (minor may be empty): "
                   "one extra copy-number panel per label (e.g. other tools' segments)")
    x.add_argument("--calls2", help="second ClinCNV calls folder (e.g. --triploid runs), shown as an extra panel")
    x.add_argument("--calls2-label", default="with --triploid")
    x.add_argument("--calls2-default", default="2/1", help="default state of the second run outside calls")
    a = p.parse_args()
    {"tables": cmd_tables, "plots": cmd_plots, "pertumor": cmd_pertumor, "fig4": cmd_fig4}[a.cmd](a)


if __name__ == "__main__":
    main()
