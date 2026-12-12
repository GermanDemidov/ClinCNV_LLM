#!/usr/bin/env python3
"""Tandem-duplication truth from long-read insertion calls that carry their sequence.

The long-read callsets record duplications as insertions. An insertion is taken as a
tandem duplication when its inserted sequence matches the reference right next to it:
>= --min-identity of its k-mers (k=15) occur in the flanking reference window on one side.
The duplicated reference segment ([pos-L, pos) or [pos, pos+L)) becomes the gain.

    build_dup_truth.py --vcf svim.asm.hg38.bcf:ont --ref GRCh38.fa --samples s.txt \
        --chain hg38ToHg19.over.chain.gz --bed targets.bed --out truth_dup.tsv

Output columns as build_truth.py: sample chr start end length copies_gained source n_targets pop_af af_source
(pop_af = allele frequency over all samples of the callset).
"""
import argparse
import collections
import subprocess
import sys

import pysam

sys.path.insert(0, __import__("os").path.dirname(__file__))
from build_truth import contained_targets, lift, read_bed  # noqa: E402

K = 15


def kmers(s):
    return {s[i:i + K] for i in range(len(s) - K + 1)}


def tandem_side(seq, ref, chrom, pos, min_id):
    """Return (start, end) of the duplicated reference segment, or None."""
    L = len(seq)
    if L < 2 * K:
        return None
    ks = kmers(seq.upper())
    best = None
    pad = 50
    for side, (a, b) in (("right", (pos, pos + L + pad)), ("left", (max(0, pos - L - pad), pos))):
        win = ref.fetch(chrom, a, b).upper()
        if not win:
            continue
        wk = kmers(win)
        ident = len(ks & wk) / len(ks)
        if ident >= min_id and (best is None or ident > best[0]):
            best = (ident, (pos, pos + L) if side == "right" else (pos - L, pos))
    return None if best is None else best[1]


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--vcf", required=True, help="path:label (insertions with ALT sequence)")
    p.add_argument("--ref", required=True, help="reference FASTA of the VCF build (indexed)")
    p.add_argument("--samples", required=True)
    p.add_argument("--chain", required=True, help="UCSC chain, or 'none'")
    p.add_argument("--bed", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--min-targets", type=int, default=1)
    p.add_argument("--min-len", type=int, default=100)
    p.add_argument("--min-identity", type=float, default=0.7,
                   help="0.7: carriers show a coverage rise in ~75%% of rare sites (0.9: ~83%%, 0.5-0.7: ~56%%)")
    p.add_argument("--chroms", default="", help="comma list to restrict (e.g. chr1,chr2,chr3)")
    a = p.parse_args()
    lo = None
    if a.chain != "none":
        from pyliftover import LiftOver
        lo = LiftOver(a.chain)
    ref = pysam.FastaFile(a.ref)
    wanted = set(open(a.samples).read().split())
    starts, ends = read_bed(a.bed)
    chroms = set(a.chroms.split(",")) if a.chroms else None
    path, label = a.vcf.rsplit(":", 1)
    names = subprocess.run(["bcftools", "query", "-l", path], capture_output=True, text=True,
                           check=True).stdout.split()
    q = subprocess.Popen(["bcftools", "query", "-i", f'INFO/SVTYPE="INS" && INFO/SVLEN>={a.min_len}',
                          "-f", "%CHROM\t%POS\t%ALT[\t%GT]\n", path], stdout=subprocess.PIPE, text=True)
    stats = collections.Counter()
    with open(a.out, "w") as o:
        o.write("sample\tchr\tstart\tend\tlength\tcopies_gained\tsource\tn_targets\tpop_af\taf_source\n")
        for line in q.stdout:
            f = line.rstrip("\n").split("\t")
            c, pos, alt = f[0], int(f[1]), f[2]
            if chroms and c not in chroms:
                continue
            for ai, allele in enumerate(alt.split(","), 1):
                if allele.startswith("<") or len(allele) - 1 < a.min_len:
                    stats["no_sequence_or_short"] += 1
                    continue
                seg = tandem_side(allele[1:], ref, c, pos, a.min_identity)
                if seg is None:
                    stats["not_tandem"] += 1
                    continue
                stats["tandem"] += 1
                s38, e38 = seg
                if lo is None:
                    a1, a2 = (c, s38), (c, e38)
                else:
                    a1, a2 = lift(lo, c, s38), lift(lo, c, e38)
                if not a1 or not a2 or a1[0] != a2[0]:
                    stats["unlifted"] += 1
                    continue
                s37, e37 = sorted((a1[1], a2[1]))
                L = e38 - s38
                if abs((e37 - s37) - L) > 0.1 * L + 10:
                    stats["size_changed"] += 1
                    continue
                nt = contained_targets(starts, ends, a1[0], s37, e37)
                if nt < a.min_targets:
                    stats["no_whole_target"] += 1
                    continue
                ac = an = 0
                carriers = []
                for smp, gt in zip(names, f[3:]):
                    al = [x for x in gt.replace("|", "/").split("/") if x != "."]
                    k = sum(x == str(ai) for x in al)
                    ac += k
                    an += len(al)
                    if k and smp in wanted:
                        carriers.append((smp, k))
                af = ac / an if an else float("nan")
                stats["sites_kept"] += 1
                for smp, k in carriers:
                    o.write(f"{smp}\t{a1[0]}\t{s37}\t{e37}\t{L}\t{k}\t{label}\t{nt}\t{af:.5f}\t{label}\n")
                    stats["sample_events"] += 1
    q.wait()
    for k, v in sorted(stats.items()):
        print(k, v, sep="\t", file=sys.stderr)


if __name__ == "__main__":
    main()
