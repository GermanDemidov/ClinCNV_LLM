#!/usr/bin/env python3
"""Score ClinCNV germline deletion calls against long-read truth (build_truth.py).

    score_germline.py --calls out/normal --truth truth_del_grch37.tsv \
        --truth-all truth_del_all_grch37.tsv --label current --out score_current.tsv

Sensitivity: truth deletions that fully contain >= 1 target (--truth) hit by a
loss call (CN < 2) of the same sample, any overlap. Precision: loss calls of
samples that have a truth source, counted as true when they overlap any lifted
long-read deletion of that sample (--truth-all, no target filter), so a call on
a real but partly covered deletion is not a false positive. Autosomes only.
Gains are counted but not scored: the long-read sets record duplications as
point insertions.
"""
import argparse
import collections
import os


def load_truth(path):
    t = collections.defaultdict(list)
    src = collections.defaultdict(set)
    for line in open(path):
        if line.startswith("sample\t"):
            continue
        smp, c, s, e, length, k, source, nt = line.rstrip("\n").split("\t")
        if c in ("chrX", "chrY"):
            continue
        t[smp].append((c, int(s), int(e), int(k), source, int(nt)))
        src[smp].add(source)
    return t, src


def load_calls(folder):
    calls = {}
    for smp in os.listdir(folder):
        f = os.path.join(folder, smp, f"{smp}_cnvs.tsv")
        if not os.path.exists(f):
            continue
        rows = []
        for line in open(f):
            if line.startswith("#"):
                continue
            x = line.split("\t")
            if x[0] in ("chrX", "chrY"):
                continue
            rows.append((x[0], int(x[1]), int(x[2]), int(float(x[3])), float(x[4])))
        calls[smp] = rows
    return calls


def overlaps(a, b):
    return a[0] == b[0] and a[1] < b[2] and b[1] < a[2]


def tbin(n):
    return "1" if n == 1 else "2" if n == 2 else "3-5" if n <= 5 else "6+"


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--calls", required=True)
    p.add_argument("--truth", required=True)
    p.add_argument("--truth-all", required=True)
    p.add_argument("--label", required=True)
    p.add_argument("--out", required=True)
    a = p.parse_args()
    truth, src = load_truth(a.truth)
    truth_all, src_all = load_truth(a.truth_all)
    calls = load_calls(a.calls)
    rows = []
    sens = collections.Counter()
    # how common each truth deletion is among the samples with that truth source:
    # cohort methods cannot see deletions that most of the cohort carries
    carriers = collections.Counter()
    n_src = collections.Counter()
    for smp, events in truth_all.items():
        for source in src_all[smp]:
            n_src[source] += 1
    for smp, events in truth.items():
        for c, s, e, k, source, nt in set(events):
            carriers[source, c, s, e] += 1
    for smp, events in truth.items():
        if smp not in calls:
            continue
        losses = [c for c in calls[smp] if c[3] < 2]
        seen = set()
        for c, s, e, k, source, nt in events:
            key = (source, c, s, e)
            if key in seen:
                continue
            seen.add(key)
            hit = any(overlaps((c, s, e), l) for l in losses)
            f = carriers[source, c, s, e] / n_src[source]
            fbin = "freq<5%" if f < 0.05 else "freq5-20%" if f < 0.2 else "freq>=20%"
            for strat in (f"targets={tbin(nt)}", f"copies_lost={k}", fbin, "all"):
                sens[source, strat, "n"] += 1
                sens[source, strat, "hit"] += hit
    for (source, strat, what), v in sorted(sens.items()):
        if what == "n":
            h = sens[source, strat, "hit"]
            rows.append((a.label, "sensitivity", source, strat, h, v, h / v if v else float("nan")))
    prec = collections.Counter()
    for smp, cs in calls.items():
        if smp not in src_all:
            continue
        group = "hgsvc3_samples" if "hgsvc3" in src_all[smp] else "ont_only_samples"
        dels = truth_all.get(smp, [])
        for c in cs:
            kind = "loss" if c[3] < 2 else "gain"
            prec[group, kind, "n"] += 1
            if kind == "loss":
                prec[group, kind, "tp"] += any(overlaps(c, d[:3]) for d in dels)
    for group in ("hgsvc3_samples", "ont_only_samples"):
        n, tp = prec[group, "loss", "n"], prec[group, "loss", "tp"]
        rows.append((a.label, "precision", group, "loss", tp, n, tp / n if n else float("nan")))
        rows.append((a.label, "calls", group, "gain", "", prec[group, "gain", "n"], ""))
    with open(a.out, "w") as o:
        o.write("version\tmetric\ttruth\tstratum\thits\ttotal\tvalue\n")
        for r in rows:
            o.write("\t".join(str(x) if not isinstance(x, float) else f"{x:.3f}" for x in r) + "\n")
    for r in rows:
        print(*[x if not isinstance(x, float) else f"{x:.3f}" for x in r], sep="\t")


if __name__ == "__main__":
    main()
