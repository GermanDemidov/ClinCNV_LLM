#!/usr/bin/env python3
"""Flag WGS truth events that show no coverage change in that sample (likely truth errors).

usage: flag_truth_wgs.py --cov matrix.cov [--par chrX:a-b;chrX:c-d] [--sex-out sexes.tsv] in1.tsv out1.tsv [in2 out2 ...]

Coverage of each sample is divided by its autosomal median, then by the median of each bin over
the samples of the same expected copy number. Expected copies E: 2 on autosomes and chrX PARs,
on the rest of chrX 2 in women and 1 in men (sex from chrY/chrX coverage).
Normalised copy number = E * sample / bin median; median over the bins fully inside the event.
Deletion of k copies is suspect if CN >= E - 0.3*min(k,E) (autosomes: 1.7 het, 1.4 hom);
duplication is suspect if CN <= E + 0.3 (autosomes 2.3). chrY events are not flagged.
"""
import argparse
import numpy as np

p = argparse.ArgumentParser()
p.add_argument("--cov", default="/tmp/wgs/wgs199_chr1_3.cov")
p.add_argument("--par", default="chrX:10001-2781479;chrX:155701383-156030895", help="GRCh38 PARs")
p.add_argument("--sex-out")
p.add_argument("files", nargs="+")
a = p.parse_args()

cov = a.cov
hdr = open(cov).readline().rstrip("\n").split("\t"); samples = hdr[3:]
m = np.loadtxt(cov, skiprows=1, usecols=range(3, 3 + len(samples)), dtype=np.float32)
pos = [l.split("\t")[:3] for l in open(cov).readlines()[1:]]
chrom = np.array([q[0] for q in pos]); st = np.array([int(q[1]) for q in pos]); en = np.array([int(q[2]) for q in pos])
auto = ~np.isin(chrom, ["chrX", "chrY"])
m = m / np.median(m[auto], axis=0)
par = np.zeros(len(chrom), bool)
for r in a.par.split(";"):
    c, x = r.split(":"); s0, e0 = map(int, x.split("-"))
    par |= (chrom == c) & (st >= s0 - 1) & (en <= e0)
nonpar_x = (chrom == "chrX") & ~par
male = np.zeros(len(samples), bool)
if nonpar_x.any() and (chrom == "chrY").any():
    xr = np.median(m[nonpar_x], axis=0); yr = np.median(m[chrom == "chrY"], axis=0)
    male = (yr > 0.15) & (xr < 0.75)
if a.sex_out:
    with open(a.sex_out, "w") as o:
        o.write("sample\tsex\tchrX_ratio\tchrY_ratio\n")
        for i, s in enumerate(samples):
            o.write(f"{s}\t{'M' if male[i] else 'F'}\t{np.median(m[nonpar_x, i]) if nonpar_x.any() else float('nan'):.2f}\t"
                    f"{np.median(m[chrom == 'chrY', i]) if (chrom == 'chrY').any() else float('nan'):.2f}\n")
E = np.full(m.shape, 2.0, dtype=np.float32)
E[np.ix_(nonpar_x, male)] = 1.0
ratio = np.full(m.shape, np.nan, dtype=np.float32)
for grp in (male, ~male):  # bin medians within each sex (only differs on non-PAR chrX)
    if grp.sum() == 0:
        continue
    bm = np.median(m[:, grp], axis=1)
    sub = m[:, grp]
    ok = bm > 0.15
    r = np.where(ok[:, None], E[:, grp] * sub / np.maximum(bm[:, None], 1e-6), np.nan)
    # autosomes: use all-sample medians (identical to the original script)
    ratio[:, grp] = r
bm_all = np.median(m, axis=1); ok_all = bm_all > 0.3
ratio[~nonpar_x] = np.where(ok_all[~nonpar_x, None], 2 * m[~nonpar_x] / np.maximum(bm_all[~nonpar_x, None], 1e-6), np.nan)
idx = {c: np.where(chrom == c)[0] for c in set(chrom)}
si = {s: i for i, s in enumerate(samples)}
for tin, tout in zip(a.files[0::2], a.files[1::2]):
    rows = [l.rstrip("\n").split("\t") for l in open(tin)]
    h = rows[0]; gain = h[5] == "copies_gained"
    with open(tout, "w") as o:
        o.write("\t".join(h + ["norm_cn", "suspect"]) + "\n")
        for r in rows[1:]:
            s, c, b0, b1, k = r[0], r[1], int(r[2]), int(r[3]), int(r[5])
            if s not in si or c not in idx or c == "chrY":
                o.write("\t".join(r + ["NA", "NA"]) + "\n"); continue
            ii = idx[c]; sel = ii[(st[ii] >= b0) & (en[ii] <= b1)]
            v = ratio[sel, si[s]]; v = v[~np.isnan(v)]
            if len(v) == 0:
                o.write("\t".join(r + ["NA", "NA"]) + "\n"); continue
            x = float(np.median(v))  # median over contained bins
            e = float(np.median(E[sel, si[s]]))
            sus = (x <= e + 0.3) if gain else (x >= e - 0.3 * min(k, e))
            o.write("\t".join(r + [f"{x:.2f}", "1" if sus else "0"]) + "\n")
