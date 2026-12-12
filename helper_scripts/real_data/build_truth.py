#!/usr/bin/env python3
"""Per-sample deletion truth set from long-read SV callsets, lifted to GRCh37 and
restricted to events ClinCNV can see (German's rule: the event must fully contain
at least one whole target or bin).

    build_truth.py --vcf HGSVC3.vcf.gz:hgsvc3 svim.asm.hg38.bcf:ont \
        --samples selected_200.txt --chain hg38ToHg19.over.chain.gz \
        --bed panel_all.bed --out truth_del_grch37.tsv

Output columns: sample chr start end length copies_lost source n_targets pop_af af_source
pop_af = allele frequency over ALL samples of a callset (not only the selected ones).
It is taken from the callset with the most samples (ONT, 908 samples) when a site there
overlaps the deletion reciprocally by >= 50%, otherwise from the deletion's own callset.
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
    p.add_argument("--svtype", default="DEL", help="DEL, or DUP for callsets that call duplications at reference coordinates (e.g. Sniffles2)")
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
    sites = []  # (label, n_samples_in_callset, chr, s37, e37, svlen, af, nt, [(sample, k)])
    for spec in a.vcf:
        path, label = spec.rsplit(":", 1)
        names = subprocess.run(["bcftools", "query", "-l", path], capture_output=True,
                               text=True, check=True).stdout.split()
        q = subprocess.Popen(["bcftools", "query", "-i", f'INFO/SVTYPE="{a.svtype}"',
                              "-f", "%CHROM\t%POS\t%INFO/SVLEN[\t%GT]\n", path],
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
            ac = an = 0
            carriers = []
            for smp, gt in zip(names, f[3:]):
                al = [x for x in gt.replace("|", "/").split("/") if x != "."]
                k = sum(x == "1" for x in al)
                ac += k
                an += len(al)
                if k and smp in wanted:
                    carriers.append((smp, k))
            af = ac / an if an else float("nan")
            nt = contained_targets(starts, ends, a1[0], s37, e37)
            sites.append((label, len(names), a1[0], s37, e37, svlen, af, nt, carriers))
        q.wait()
    # population AF from the largest callset when a site there matches reciprocally (>= 50%)
    big = max(sites, key=lambda x: x[1])[0] if sites else None
    big_sites = collections.defaultdict(list)
    for x in sites:
        if x[0] == big:
            big_sites[x[2]].append((x[3], x[4], x[6]))
    for c in big_sites:
        big_sites[c].sort()
    big_starts = {c: [x[0] for x in v] for c, v in big_sites.items()}
    maxlen = max((x[4] - x[3] for x in sites if x[0] == big), default=0)

    def big_af(c, s, e):
        lst, st = big_sites.get(c, []), big_starts.get(c, [])
        i = bisect.bisect_left(st, s - maxlen)
        best = None
        while i < len(st) and st[i] < e:
            bs, be, af = lst[i]
            ov = min(be, e) - max(bs, s)
            if ov > 0 and ov >= 0.5 * (e - s) and ov >= 0.5 * (be - bs):
                if best is None or ov > best[0]:
                    best = (ov, af)
            i += 1
        return None if best is None else best[1]

    with open(a.out, "w") as o:
        o.write("sample\tchr\tstart\tend\tlength\t" + ("copies_gained" if a.svtype == "DUP" else "copies_lost") + "\tsource\tn_targets\tpop_af\taf_source\n")
        for label, _, c, s37, e37, svlen, af, nt, carriers in sites:
            if nt < a.min_targets:
                stats[label, "no_whole_target"] += 1
                continue
            stats[label, "sites_kept"] += 1
            if not carriers:
                continue
            paf, asrc = af, label
            if label != big:
                m = big_af(c, s37, e37)
                if m is not None:
                    paf, asrc = m, big
            for smp, k in carriers:
                o.write(f"{smp}\t{c}\t{s37}\t{e37}\t{svlen}\t{k}\t{label}\t{nt}\t{paf:.5f}\t{asrc}\n")
                stats[label, "sample_events"] += 1
    for k, v in sorted(stats.items()):
        print(*k, v, sep="\t", file=sys.stderr)


if __name__ == "__main__":
    main()
