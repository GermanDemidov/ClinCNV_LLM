#!/usr/bin/env python3
"""Per-sample deletion truth set from long-read SV callsets, lifted to GRCh37 and
restricted to events ClinCNV can see (German's rule: the event must fully contain
at least one whole target or bin).

    build_truth.py --vcf HGSVC3.vcf.gz:hgsvc3 svim.asm.hg38.bcf:ont \
        --samples selected_200.txt --chain hg38ToHg19.over.chain.gz \
        --bed panel_all.bed --out truth_del_grch37.tsv

Output columns: sample chr start end length copies_lost source n_targets
Only deletions are used: the long-read sets record duplications as insertions at
one position, so their span (and the targets they cover) is not known.
"""
import argparse
import bisect
import collections
import subprocess
import sys


def read_bed(path):
    starts, ends = collections.defaultdict(list), collections.defaultdict(list)
    for line in open(path):
        c, s, e = line.split("\t")[:3]
        starts[c].append(int(s))
        ends[c].append(int(e))
    return starts, ends


def contained_targets(starts, ends, c, s, e):
    """Number of targets fully inside [s, e)."""
    st = starts.get(c)
    if not st:
        return 0
    i = bisect.bisect_left(st, s)
    n = 0
    while i < len(st) and st[i] < e:
        if ends[c][i] <= e:
            n += 1
        i += 1
    return n


def lift(lo, c, pos):
    r = lo.convert_coordinate(c, pos)
    return r[0][:2] if r else None


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--vcf", nargs="+", required=True, help="path:label")
    p.add_argument("--samples", required=True)
    p.add_argument("--chain", required=True, help="UCSC chain, or 'none' when no liftover is needed")
    p.add_argument("--bed", required=True, help="GRCh37 targets, chr-prefixed")
    p.add_argument("--out", required=True)
    p.add_argument("--min-targets", type=int, default=1,
                   help="0 keeps every lifted deletion (used to judge precision)")
    a = p.parse_args()
    lo = None
    if a.chain != "none":
        from pyliftover import LiftOver
        lo = LiftOver(a.chain)
    wanted = set(open(a.samples).read().split())
    starts, ends = read_bed(a.bed)
    stats = collections.Counter()
    with open(a.out, "w") as o:
        o.write("sample\tchr\tstart\tend\tlength\tcopies_lost\tsource\tn_targets\n")
        for spec in a.vcf:
            path, label = spec.rsplit(":", 1)
            names = subprocess.run(["bcftools", "query", "-l", path], capture_output=True,
                                   text=True, check=True).stdout.split()
            use = [s for s in names if s in wanted]
            q = subprocess.Popen(["bcftools", "query", "-s", ",".join(use), "-i",
                                  'INFO/SVTYPE="DEL"', "-f", "%CHROM\t%POS\t%INFO/SVLEN[\t%GT]\n", path],
                                 stdout=subprocess.PIPE, text=True)
            for line in q.stdout:
                f = line.rstrip("\n").split("\t")
                c, pos, svlen = f[0], int(f[1]), abs(int(f[2]))
                s38, e38 = pos, pos + svlen  # 0-based start of deleted bases = POS (VCF anchor base)
                if lo is None:  # truth already on the coverage build
                    a1, a2 = (c, s38), (c, e38)
                else:
                    a1, a2 = lift(lo, c, s38), lift(lo, c, e38)
                if not a1 or not a2 or a1[0] != a2[0]:
                    stats[label, "unlifted"] += 1
                    continue
                s37, e37 = sorted((a1[1], a2[1]))
                if abs((e37 - s37) - svlen) > 0.1 * svlen + 10:
                    stats[label, "size_changed"] += 1
                    continue
                nt = contained_targets(starts, ends, a1[0], s37, e37)
                if nt < a.min_targets:
                    stats[label, "no_whole_target"] += 1
                    continue
                for smp, gt in zip(use, f[3:]):
                    k = sum(x == "1" for x in gt.replace("|", "/").split("/"))
                    if k:
                        o.write(f"{smp}\t{a1[0]}\t{s37}\t{e37}\t{svlen}\t{k}\t{label}\t{nt}\n")
                        stats[label, "sample_events"] += 1
                stats[label, "sites_kept"] += 1
            q.wait()
    for k, v in sorted(stats.items()):
        print(*k, v, sep="\t", file=sys.stderr)


if __name__ == "__main__":
    main()
