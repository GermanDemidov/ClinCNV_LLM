#!/usr/bin/env python3
"""Exome tiling for ClinCNV (German Demidov's segmentation_before_CNV_calling trick).

Targets are split into ~120 bp overlapping pseudo-probes ("tiles") with probes_from_bed.py
from https://github.com/GermanDemidov/segmentation_before_CNV_calling. Coverage is computed
once on the elementary segments between tile borders (<tiles>.for_coverage.bed) and then
reassembled per tile with that repository's merge_segmented_coverage.py: each tile gets its
own part plus a share of the overlap proportional to the coverage of its own part.

The same segment coverage also gives the classic per-target coverage (length-weighted mean of
the segments inside each target), so one streaming pass serves both analyses.

  gc        GC content per tile (tiles with <80% ACGT are dropped), ClinCNV bed format
  assemble  per-sample segment coverage -> per-tile and per-target value columns
  matrix    paste value columns into a ClinCNV coverage matrix for a given bed
"""
import argparse
import bisect
import os
import subprocess
import sys
import tempfile
from collections import defaultdict


def read_fasta_chrom(fasta, chrom):
    out = subprocess.run(["samtools", "faidx", fasta, chrom], check=True,
                         capture_output=True, text=True).stdout
    return "".join(out.split("\n")[1:]).upper()


def read_bed(path):
    rows = []
    for line in open(path):
        if line.startswith(("#", "chr\tstart")) or not line.strip():
            continue
        f = line.rstrip("\n").split("\t")
        rows.append((f[0], int(f[1]), int(f[2])))
    return rows


def cmd_gc(a):
    tiles = read_bed(a.tiles)
    by_chrom = defaultdict(list)
    for t in tiles:
        by_chrom[t[0]].append(t)
    with open(a.out, "w") as o:
        for c in sorted(by_chrom, key=lambda x: (len(x), x)):
            seq = read_fasta_chrom(a.fasta, c.replace("chr", ""))
            for _, s, e in sorted(set(by_chrom[c]), key=lambda t: (t[1], t[2])):
                sub = seq[s:e]
                acgt = sum(sub.count(x) for x in "ACGT")
                if acgt < 0.8 * max(e - s, 1):
                    continue
                gc = (sub.count("G") + sub.count("C")) / acgt
                o.write(f"{c}\t{s}\t{e}\t{gc:.3f}\n")


def target_means(seg_rows, targets):
    """Length-weighted mean of segment coverage inside each target."""
    segs = defaultdict(list)
    for c, s, e, v in seg_rows:
        segs[c].append((s, e, v))
    for c in segs:
        segs[c].sort()
    starts = {c: [x[0] for x in segs[c]] for c in segs}
    out = {}
    for c, s, e in targets:
        lst, st = segs.get(c, []), starts.get(c, [])
        i = max(bisect.bisect_right(st, s) - 1, 0)
        tot = cov = 0.0
        while i < len(lst) and lst[i][0] < e:
            ss, se, v = lst[i]
            ov = min(se, e) - max(ss, s)
            if ov > 0:
                tot += ov
                cov += ov * v
            i += 1
        out[(c, s, e)] = cov / tot if tot else 0.0
    return out


def cmd_assemble(a):
    targets = read_bed(a.targets)
    os.makedirs(os.path.join(a.out, "tiles"), exist_ok=True)
    os.makedirs(os.path.join(a.out, "targets"), exist_ok=True)
    names = sorted(f[:-4] for f in os.listdir(a.covdir) if f.endswith(".cov"))
    for smp in names:
        out_t = os.path.join(a.out, "tiles", smp + ".cov")
        out_g = os.path.join(a.out, "targets", smp + ".cov")
        if os.path.exists(out_t) and os.path.exists(out_g):
            continue
        src = os.path.join(a.covdir, smp + ".cov")
        seg_rows = []
        for line in open(src):
            if line.startswith("#"):
                continue
            c, s, e, v = line.rstrip("\n").split("\t")
            seg_rows.append((c, int(s), int(e), float(v)))
        # per tile: the repository's own reassembly script, unchanged
        with tempfile.NamedTemporaryFile("w", suffix=".cov", delete=False) as tmp:
            tmp_path = tmp.name
        subprocess.run([sys.executable, "-I", a.merge_script, "--bed", a.tiles,
                        "--coverage", src, "--output", tmp_path], check=True,
                       stdout=subprocess.DEVNULL)
        vals = {}
        with open(tmp_path) as f:
            f.readline()  # header copied from the input
            for line in f:
                c, s, e, v = line.rstrip("\n").split("\t")
                vals[(c, int(s), int(e))] = v
        os.remove(tmp_path)
        with open(out_t + ".part", "w") as o:
            for c, s, e in read_bed(a.tiles):
                o.write(f"{c}\t{s}\t{e}\t{vals.get((c, s, e), '0')}\n")
        os.replace(out_t + ".part", out_t)
        tm = target_means(seg_rows, targets)
        with open(out_g + ".part", "w") as o:
            for c, s, e in targets:
                o.write(f"{c}\t{s}\t{e}\t{tm[(c, s, e)]:.3f}\n")
        os.replace(out_g + ".part", out_g)
        print(smp, flush=True)


def cmd_matrix(a):
    bed = read_bed(a.bed)
    samples = [l.strip() for l in open(a.samples) if l.strip()] if a.samples else \
        sorted(f[:-4] for f in os.listdir(a.covdir) if f.endswith(".cov"))
    cols = []
    for smp in samples:
        vals = {}
        for line in open(os.path.join(a.covdir, smp + ".cov")):
            c, s, e, v = line.rstrip("\n").split("\t")
            vals[(c, int(s), int(e))] = v
        cols.append([vals.get(b, "0") for b in bed])
    with open(a.out, "w") as o:
        o.write("chr\tstart\tend\t" + "\t".join(samples) + "\n")
        for i, (c, s, e) in enumerate(bed):
            o.write(f"{c}\t{s}\t{e}\t" + "\t".join(col[i] for col in cols) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = p.add_subparsers(dest="cmd", required=True)
    g = sub.add_parser("gc")
    g.add_argument("--tiles", required=True)
    g.add_argument("--fasta", required=True)
    g.add_argument("--out", required=True)
    s = sub.add_parser("assemble")
    s.add_argument("--tiles", required=True, help="probes_from_bed.py output (tile bed)")
    s.add_argument("--targets", required=True, help="original target bed")
    s.add_argument("--covdir", required=True, help="per-sample segment coverage (.cov)")
    s.add_argument("--merge-script", required=True, help="path to merge_segmented_coverage.py")
    s.add_argument("--out", required=True)
    m = sub.add_parser("matrix")
    m.add_argument("--bed", required=True)
    m.add_argument("--covdir", required=True)
    m.add_argument("--samples")
    m.add_argument("--out", required=True)
    a = p.parse_args()
    {"gc": cmd_gc, "assemble": cmd_assemble, "matrix": cmd_matrix}[a.cmd](a)


if __name__ == "__main__":
    main()
