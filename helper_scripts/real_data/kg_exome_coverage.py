#!/usr/bin/env python3
"""Per-target coverage for 1000 Genomes phase 3 exomes, streamed from the public S3 bucket.

Real-data benchmark helper (see doc/benchmark). For each sample the BAM (or a
per-chromosome slice) is downloaded to a temporary file, mosdepth computes the
mean depth per target (MAPQ >= 5, like ngs-bits BedCoverage -min_mapq 5), and
the BAM is deleted. Only the per-sample coverage file is kept, so the job can
be stopped and resumed at any time.

    kg_exome_coverage.py bed     --targets 20130108.exome.targets.bed --fasta hs37d5.fa \
                                 --chroms 11,20 --out panel.bed
    kg_exome_coverage.py extract --index 20130502.exome.alignment.index --samples samples.txt \
                                 --bed panel.bed --slice chrom20 --outdir cov/ --threads 4
    kg_exome_coverage.py merge   --bed panel.bed --covdir cov20/ cov11/ --out coverages.cov

--slice chrom11 / chrom20 uses the small per-chromosome BAMs the bucket provides
(cheap pilot); --slice mapped uses the whole-exome BAM.
"""
import argparse
import gzip
import os
import subprocess
import sys
import tempfile
import time

BUCKET = "https://1000genomes.s3.amazonaws.com/phase3/"


def read_fasta_chrom(fasta, chrom):
    out = subprocess.run(["samtools", "faidx", fasta, chrom], check=True,
                         capture_output=True, text=True).stdout
    return "".join(out.split("\n")[1:]).upper()


def cmd_bed(a):
    chroms = a.chroms.split(",")
    rows = {}
    for line in open(a.targets):
        f = line.split()
        if len(f) < 3:
            continue
        c = f[0].replace("chr", "")
        if c in chroms:
            rows.setdefault(c, []).append((int(f[1]), int(f[2])))
    with open(a.out, "w") as out:
        for c in chroms:
            seq = read_fasta_chrom(a.fasta, c)
            # merge overlapping/abutting targets, as ClinCNV expects disjoint regions
            merged = []
            for s, e in sorted(rows.get(c, [])):
                if merged and s <= merged[-1][1]:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s, e])
            for s, e in merged:
                sub = seq[s:e]
                acgt = sum(sub.count(x) for x in "ACGT")
                if acgt < 0.8 * (e - s):
                    continue
                gc = (sub.count("G") + sub.count("C")) / acgt
                out.write(f"chr{c}\t{s}\t{e}\t{gc:.3f}\n")


def bam_url(index, sample, slice_):
    for line in open(index):
        p = line.split("\t")[0]
        if p.startswith(f"data/{sample}/exome_alignment/{sample}.{slice_}.") and p.endswith(".bam"):
            return BUCKET + p
    return None


def download(url, path, tries=4):
    for i in range(tries):
        try:
            # curl is several times faster than urllib on large files
            subprocess.run(["curl", "-sSf", "-o", path, url], check=True)
            return
        except Exception as e:  # network hiccup: back off and retry
            if i == tries - 1:
                raise
            time.sleep(5 * 2 ** i)
            print(f"retry {url}: {e}", file=sys.stderr)


def cmd_extract(a):
    os.makedirs(a.outdir, exist_ok=True)
    # one file per process: parallel workers sharing an outdir must not overwrite each other's bed
    nochr_bed = os.path.join(a.outdir, f".bed_nochr.{os.getpid()}.bed")
    with open(a.bed) as f, open(nochr_bed, "w") as o:
        for line in f:
            c, s, e = line.split()[:3]  # tolerate a bare 3-column bed (trailing newline)
            o.write(f"{c.replace('chr', '')}\t{s}\t{e}\n")
    samples = [l.strip() for l in open(a.samples) if l.strip()]
    t_start = time.time()
    for smp in samples:
        if a.stop_after and time.time() - t_start > a.stop_after:
            break  # resumable: the next run continues with the remaining samples
        out = os.path.join(a.outdir, f"{smp}.cov")
        if os.path.exists(out):
            continue
        url = bam_url(a.index, smp, a.slice)
        if url is None:
            print(f"{smp}: no {a.slice} BAM in index", file=sys.stderr)
            continue
        if a.fasta and a.slice == "mapped":
            url = url + ".cram"  # the bucket's CRAM copy (needs --fasta), ~3x smaller
        with tempfile.TemporaryDirectory(dir=a.tmp) as td:
            bam = os.path.join(td, "x.cram" if url.endswith(".cram") else "x.bam")
            t0 = time.time()
            download(url, bam)
            download(url + (".crai" if url.endswith(".cram") else ".bai"),
                     bam + (".crai" if url.endswith(".cram") else ".bai"))
            size = os.path.getsize(bam)
            pre = os.path.join(td, "m")
            fasta = ["-f", a.fasta] if bam.endswith(".cram") else []
            subprocess.run([a.mosdepth, "-n", "-x", "-Q", "5", "-t", str(a.threads),
                            "-b", nochr_bed] + fasta + [pre, bam], check=True)
            # header line #RG/centre is useful to explain batches
            rg = subprocess.run(["samtools", "view", "-H", bam] + (["-T", a.fasta] if fasta else []), capture_output=True,
                                text=True).stdout
            centres = sorted({t[3:] for l in rg.splitlines() if l.startswith("@RG")
                              for t in l.split("\t") if t.startswith("CN:")})
            tmp_out = out + ".part"
            with gzip.open(pre + ".regions.bed.gz", "rt") as f, open(tmp_out, "w") as o:
                o.write(f"#centre={','.join(centres)}\turl={url}\n")
                for line in f:
                    c, s, e, v = line.rstrip("\n").split("\t")
                    if a.slice.startswith("chrom") and c != a.slice[5:]:
                        continue  # a slice BAM holds one chromosome only
                    o.write(f"chr{c}\t{s}\t{e}\t{v}\n")
            os.replace(tmp_out, out)
            print(f"{smp}\t{size/1e6:.0f} MB\t{time.time()-t0:.0f} s\t{','.join(centres)}",
                  flush=True)


def cmd_merge(a):
    bed = [l.rstrip("\n").split("\t")[:3] for l in open(a.bed)]
    # several folders (e.g. one per chromosome slice): a sample must be in all of them
    names = None
    for d in a.covdir:
        n = {f[:-4] for f in os.listdir(d) if f.endswith(".cov")}
        names = n if names is None else names & n
    cols = []
    for smp in sorted(names):
        vals = {}
        for d in a.covdir:
            for line in open(os.path.join(d, smp + ".cov")):
                if line.startswith("#"):
                    continue
                c, s, e, v = line.rstrip("\n").split("\t")
                vals[(c, s, e)] = v
        cols.append((smp, [vals.get(tuple(b), "0") for b in bed]))
    with open(a.out, "w") as o:
        o.write("chr\tstart\tend\t" + "\t".join(n for n, _ in cols) + "\n")
        for i, b in enumerate(bed):
            o.write("\t".join(b) + "\t" + "\t".join(v[i] for _, v in cols) + "\n")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest="cmd", required=True)
    b = sp.add_parser("bed")
    b.add_argument("--targets", required=True)
    b.add_argument("--fasta", required=True)
    b.add_argument("--chroms", default=",".join([str(i) for i in range(1, 23)] + ["X", "Y"]))
    b.add_argument("--out", required=True)
    e = sp.add_parser("extract")
    e.add_argument("--index", required=True)
    e.add_argument("--samples", required=True)
    e.add_argument("--bed", required=True)
    e.add_argument("--slice", default="mapped", choices=["mapped", "chrom11", "chrom20"])
    e.add_argument("--outdir", required=True)
    e.add_argument("--threads", type=int, default=2)
    e.add_argument("--mosdepth", default="mosdepth")
    e.add_argument("--tmp", default=None)
    e.add_argument("--stop-after", type=float, default=None,
                   help="start no new sample after this many seconds")
    e.add_argument("--fasta", default=None, help="hs37d5 FASTA: with --slice mapped, read the CRAM copy")
    m = sp.add_parser("merge")
    m.add_argument("--bed", required=True)
    m.add_argument("--covdir", required=True, nargs="+")
    m.add_argument("--out", required=True)
    a = p.parse_args()
    {"bed": cmd_bed, "extract": cmd_extract, "merge": cmd_merge}[a.cmd](a)


if __name__ == "__main__":
    main()
