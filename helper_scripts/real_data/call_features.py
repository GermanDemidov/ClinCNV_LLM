#!/usr/bin/env python3
"""Per-call table for the true vs false positive analysis (real-data germline report).

    call_features.py CALLS_DIR TRUTH_ALL OUT.tsv

Deletion calls (CN < 2) of the people with HGSVC3 truth, scored exactly as the
precision in score_germline.py: true when the call overlaps any lifted long-read
deletion of that person (TRUTH_ALL, no target filter); rare = no other person of the
cohort has a loss call overlapping it reciprocally >= 50%. chrX/chrY and IG loci left
out. Writes one row per call with length, number of regions (targets or 1 kb bins),
score (loglikelihood), score per region, score per kb and q-value.
"""
import bisect
import collections
import glob
import os
import sys

from score_germline import in_ig, load_truth, overlaps


def main():
    calls_dir, truth_all, out = sys.argv[1:4]
    truth, src = load_truth(truth_all)
    calls = collections.defaultdict(list)
    by_chr = collections.defaultdict(list)
    for f in glob.glob(os.path.join(calls_dir, "*", "*_cnvs.tsv")):
        smp = os.path.basename(os.path.dirname(f))
        for line in open(f):
            if line.startswith("#"):
                continue
            x = line.rstrip("\r\n").split("\t")
            c, s, e, cn = x[0], int(x[1]), int(x[2]), int(float(x[3]))
            if c in ("chrX", "chrY") or in_ig(c, s, e) or cn >= 2:
                continue
            row = (c, s, e, cn, float(x[4]), int(x[5]), float(x[9]))
            calls[smp].append(row)
            by_chr[c].append((s, e, smp))
    starts = {}
    for c in by_chr:
        by_chr[c].sort()
        starts[c] = [v[0] for v in by_chr[c]]

    def carriers(c, s, e):
        L = e - s
        lo = bisect.bisect_left(starts[c], s - 2 * L)
        hi = bisect.bisect_left(starts[c], e)
        n = set()
        for os_, oe, smp in by_chr[c][lo:hi]:
            ov = min(oe, e) - max(os_, s)
            if ov > 0 and ov >= 0.5 * L and ov >= 0.5 * (oe - os_):
                n.add(smp)
        return len(n)

    with open(out, "w") as fo:
        fo.write("sample\tchr\tstart\tend\tcn\tlength\tn_regions\tloglik\tloglik_per_region\t"
                 "loglik_per_kb\tqvalue\trare\ttrue_call\n")
        for smp, rows in sorted(calls.items()):
            if "hgsvc3" not in src.get(smp, ()):
                continue
            dels = truth.get(smp, [])
            for c, s, e, cn, ll, nr, q in rows:
                tp = any(overlaps((c, s, e), d[:3]) for d in dels)
                rare = carriers(c, s, e) == 1
                fo.write(f"{smp}\t{c}\t{s}\t{e}\t{cn}\t{e - s}\t{nr}\t{ll:g}\t{ll / nr:.3f}\t"
                         f"{1000 * ll / (e - s):.3f}\t{q:g}\t{int(rare)}\t{int(tp)}\n")


if __name__ == "__main__":
    main()
