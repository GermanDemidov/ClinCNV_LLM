#!/usr/bin/env python3
"""Breakpoint accuracy of found germline CNVs (real-data report).

    breakpoint_accuracy.py exome  CALLS_DIR TARGETS_BED DEL_TRUTH DUP_TRUTH OUT.tsv
    breakpoint_accuracy.py genome CALLS_DIR DEL_TRUTH DUP_TRUTH OUT.tsv

Only rare (pop AF < 1%) truth events (deletions: ONT svim-asm, as in the report headline) that were found are measured (truth files from
flag_truth_*.py: n_targets >= 1, pop_af in column 9). For each event the same-kind
calls of that person that overlap it are joined: the left breakpoint of the call is
the start of the leftmost one, the right breakpoint the end of the rightmost one.

Signed error per breakpoint: positive = the call reaches outside the expected
breakpoint (too long), negative = the call stops inside it (too short).

exome: the expected breakpoints are the start of the leftmost target lying fully
inside the event and the end of the rightmost such target, since sequence between
targets is not covered. The error is counted in targets.
genome: the expected breakpoints are the long-read breakpoints themselves. Error in
bp; the event length is reported too, so events > 5 kb can be expressed in percent.
The output has one row per breakpoint.
"""
import bisect
import collections
import glob
import os
import sys

IG_LOCI = [("chr14", 105_550_000, 107_300_000), ("chr22", 22_300_000, 23_300_000),
           ("chr2", 88_850_000, 90_300_000)]


def in_ig(c, s, e):
    return any(c == ic and s < ie and is_ < e for ic, is_, ie in IG_LOCI)


def load_calls(folder):
    calls = collections.defaultdict(list)
    for f in glob.glob(os.path.join(folder, "*", "*_cnvs.tsv")):
        smp = os.path.basename(os.path.dirname(f))
        for line in open(f):
            if line.startswith("#"):
                continue
            x = line.rstrip("\r\n").split("\t")
            calls[smp, x[0]].append((int(x[1]), int(x[2]), int(float(x[3]))))
    return calls


def load_truth(path):
    seen = set()  # first row of a (sample, source, event) wins, as in score_germline.py
    for line in open(path):
        if line.startswith("sample\t"):
            continue
        r = line.rstrip("\n").split("\t")
        c, s, e = r[1], int(r[2]), int(r[3])
        if (r[0], r[6], c, s, e) in seen:
            continue
        seen.add((r[0], r[6], c, s, e))
        if c in ("chrX", "chrY") or in_ig(c, s, e) or int(r[7]) < 1:
            continue
        try:
            af = float(r[8])
        except ValueError:
            continue
        if af != af or af >= 0.01:
            continue
        suspect = r[-1] if r[-1] in ("0", "1") else "0"
        yield r[0], c, s, e, suspect, r[6]


def main():
    mode = sys.argv[1]
    if mode == "exome":
        calls_dir, bed, del_t, dup_t, out = sys.argv[2:7]
        tg = collections.defaultdict(list)
        for line in open(bed):
            x = line.split("\t")
            tg[x[0]].append((int(x[1]), int(x[2])))
        for c in tg:
            tg[c].sort()
        starts = {c: [t[0] for t in v] for c, v in tg.items()}
    else:
        calls_dir, del_t, dup_t, out = sys.argv[2:6]
    calls = load_calls(calls_dir)
    samples = {k[0] for k in calls} | {os.path.basename(os.path.dirname(f)) for f in
                                       glob.glob(os.path.join(calls_dir, "*", "*_cnvs.tsv"))}
    with open(out, "w") as fo:
        fo.write("kind\tsample\tchr\tstart\tend\tlength\tsuspect\tn_calls\tside\terror_bp\terror_targets\n")
        for kind, path in (("del", del_t), ("dup", dup_t)):
            for smp, c, s, e, suspect, source in load_truth(path):
                if kind == "del" and source != "ont":  # headline truth: ONT deletions
                    continue
                if smp not in samples:
                    continue
                hit = [x for x in calls.get((smp, c), [])
                       if x[0] < e and x[1] > s and ((x[2] < 2) if kind == "del" else (x[2] > 2))]
                if not hit:
                    continue
                cs, ce = min(h[0] for h in hit), max(h[1] for h in hit)
                if mode == "exome":
                    st, v = starts[c], tg[c]
                    i = bisect.bisect_left(st, s)          # first target starting at/after s
                    inner = [j for j in range(i, len(v)) if v[j][0] < e]
                    inner = [j for j in inner if v[j][1] <= e]
                    if not inner:
                        continue
                    lo, hi = inner[0], inner[-1]
                    es, ee = v[lo][0], v[hi][1]
                    ci = bisect.bisect_left(st, cs - 2)       # target index of the call start
                    cj = bisect.bisect_right(st, ce) - 1       # last target starting before call end
                    errs = (("left", es - cs, lo - ci), ("right", ce - ee, cj - hi))
                else:
                    errs = (("left", s - cs, ""), ("right", ce - e, ""))
                for side, eb, et in errs:
                    fo.write(f"{kind}\t{smp}\t{c}\t{s}\t{e}\t{e - s}\t{suspect}\t{len(hit)}\t{side}\t{eb}\t{et}\n")


if __name__ == "__main__":
    main()
