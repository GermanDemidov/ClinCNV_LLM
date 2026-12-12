#!/usr/bin/env python3
"""Score ClinCNV germline deletion calls against long-read truth (build_truth.py).

    score_germline.py --calls out/normal --truth truth_del_grch37.tsv \
        --truth-all truth_del_all_grch37.tsv --label current --out score_current.tsv

Sensitivity: truth deletions that fully contain >= 1 target (--truth) hit by a
loss call (CN < 2) of the same sample, any overlap. Precision: loss calls of
samples that have a truth source, counted as true when they overlap any lifted
long-read deletion of that sample (--truth-all, no target filter), so a call on
a real but partly covered deletion is not a false positive. Autosomes only.
With --kind gain the truth is tandem duplications (build_dup_truth.py) and gain calls
(CN > 2) are scored; "loss" in the output then means the scored kind.
"""
import argparse
import collections
import os


# Immunoglobulin loci (GRCh37): lymphoblastoid lines carry clonal V(D)J deletions there
# that differ between DNA batches, so long-read and exome DNA disagree. Left out.
IG_LOCI = [("chr14", 105_550_000, 107_300_000), ("chr22", 22_300_000, 23_300_000),
           ("chr2", 88_850_000, 90_300_000)]


def in_ig(c, s, e):
    return any(c == ic and s < ie and is_ < e for ic, is_, ie in IG_LOCI)


def load_truth(path):
    t = collections.defaultdict(list)
    src = collections.defaultdict(set)
    for line in open(path):
        if line.startswith("sample\t"):
            continue
        f = line.rstrip("\n").split("\t")
        smp, c, s, e, length, k, source, nt = f[:8]
        paf = float(f[8]) if len(f) > 8 else float("nan")  # population AF (build_truth.py)
        if c in ("chrX", "chrY") or in_ig(c, int(s), int(e)):
            continue
        t[smp].append((c, int(s), int(e), int(k), source, int(nt), paf))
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
            if x[0] in ("chrX", "chrY") or in_ig(x[0], int(x[1]), int(x[2])):
                continue
            rows.append((x[0], int(x[1]), int(x[2]), int(float(x[3])), float(x[4]), int(x[5])))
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
    p.add_argument("--kind", choices=("loss", "gain"), default="loss",
                   help="gain: truth = tandem duplications (build_dup_truth.py), scored with gain calls")
    a = p.parse_args()
    is_kind = (lambda cn: cn < 2) if a.kind == "loss" else (lambda cn: cn > 2)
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
        for c, s, e, k, source, nt, paf in set(events):
            carriers[source, c, s, e] += 1
    for smp, events in truth.items():
        if smp not in calls:
            continue
        losses = [c for c in calls[smp] if is_kind(c[3])]
        seen = set()
        for c, s, e, k, source, nt, paf in events:
            key = (source, c, s, e)
            if key in seen:
                continue
            seen.add(key)
            hit = any(overlaps((c, s, e), l) for l in losses)
            f = carriers[source, c, s, e] / n_src[source]
            fbin = "freq<5%" if f < 0.05 else "freq5-20%" if f < 0.2 else "freq>=20%"
            strata = [f"targets={tbin(nt)}", f"copies_lost={k}", fbin, "all",
                      f"{fbin},targets={tbin(nt)}"]
            if paf == paf:  # population AF known: rare (<1%) deletions are their own group
                pbin = "popAF<1%" if paf < 0.01 else "popAF1-5%" if paf < 0.05 else "popAF>=5%"
                strata += [pbin, f"{pbin},targets={tbin(nt)}"]
            for strat in strata:
                sens[source, strat, "n"] += 1
                sens[source, strat, "hit"] += hit
    for (source, strat, what), v in sorted(sens.items()):
        if what == "n":
            h = sens[source, strat, "hit"]
            rows.append((a.label, "sensitivity", source, strat, h, v, h / v if v else float("nan")))
    prec = collections.Counter()
    # cohort frequency of a loss call: samples with a loss overlapping it reciprocally >= 50%
    all_losses = collections.defaultdict(list)
    for smp, cs in calls.items():
        for c in cs:
            if is_kind(c[3]):
                all_losses[c[0]].append((c[1], c[2], smp))

    def cohort_carriers(c):
        n = set()
        for s, e, smp in all_losses[c[0]]:
            ov = min(e, c[2]) - max(s, c[1])
            if ov > 0 and ov >= 0.5 * (c[2] - c[1]) and ov >= 0.5 * (e - s):
                n.add(smp)
        return len(n)

    for smp, cs in calls.items():
        if smp not in src_all:
            continue
        group = "hgsvc3_samples" if "hgsvc3" in src_all[smp] else "ont_only_samples"
        dels = truth_all.get(smp, [])
        for c in cs:
            rare = is_kind(c[3]) and cohort_carriers(c) == 1  # singleton: <1% in a 200-sample cohort
            kind = "loss" if is_kind(c[3]) else "other"
            prec[group, kind, "n"] += 1
            if kind == "loss":
                tp = any(overlaps(c, d[:3]) for d in dels)
                prec[group, kind, "tp"] += tp
                prec[group, f"loss,targets={tbin(c[5])}", "n"] += 1
                prec[group, f"loss,targets={tbin(c[5])}", "tp"] += tp
                if rare:  # loss seen in no other sample of the cohort
                    prec[group, "loss,singleton", "n"] += 1
                    prec[group, "loss,singleton", "tp"] += tp
                    prec[group, f"loss,singleton,targets={tbin(c[5])}", "n"] += 1
                    prec[group, f"loss,singleton,targets={tbin(c[5])}", "tp"] += tp
    for group in ("hgsvc3_samples", "ont_only_samples"):
        n, tp = prec[group, "loss", "n"], prec[group, "loss", "tp"]
        rows.append((a.label, "precision", group, "loss", tp, n, tp / n if n else float("nan")))
        for k in [f"loss,targets={b}" for b in ("1", "2", "3-5", "6+")] + ["loss,singleton"] + \
                [f"loss,singleton,targets={b}" for b in ("1", "2", "3-5", "6+")]:
            n, tp = prec[group, k, "n"], prec[group, k, "tp"]
            rows.append((a.label, "precision", group, k, tp, n, tp / n if n else float("nan")))
        rows.append((a.label, "calls", group, "other", "", prec[group, "other", "n"], ""))
    with open(a.out, "w") as o:
        o.write("version\tmetric\ttruth\tstratum\thits\ttotal\tvalue\n")
        for r in rows:
            o.write("\t".join(str(x) if not isinstance(x, float) else f"{x:.3f}" for x in r) + "\n")
    for r in rows:
        print(*[x if not isinstance(x, float) else f"{x:.3f}" for x in r], sep="\t")


if __name__ == "__main__":
    main()
