#!/usr/bin/env python3
"""Tumor-only real-data benchmark on CCLE exomes (Agilent, hg38) with SNP6 array truth.

Data (open, no credentials):
  * BAMs: https://depmap-omics-ccle.s3.amazonaws.com (metadata/inventory.csv)
  * truth: CCLE 2012 Affymetrix SNP6 segments (hg19), cBioPortal datahub
    public/cellline_ccle_broad/data_cna_hg19.seg

    ccle_tumor_only.py select  --inventory inventory.csv --seg data_cna_hg19.seg --n 100 --out samples.tsv
    ccle_tumor_only.py bed     --quantized fib.quantized.bed.gz --fasta hg38.fa --out targets_gc.bed
    ccle_tumor_only.py offbed  --bed targets_gc.bed --fasta hg38.fa --out offtarget_gc.bed
    ccle_tumor_only.py extract --samples samples.tsv --bed targets_gc.bed --offbed offtarget_gc.bed \
                               --panel snps.tsv.gz --outdir per_sample/ --tmp /tmp/bams --workers 2
    ccle_tumor_only.py merge   --bed targets_gc.bed --covdir per_sample/ --samples samples.tsv \
                               --out all.cov [--suffix .off.cov --bed offtarget_gc.bed]
    ccle_tumor_only.py truth   --seg data_cna_hg19.seg --samples samples.tsv \
                               --chain hg19ToHg38.over.chain.gz --out truth_hg38.tsv

Extraction downloads each BAM with parallel range requests (S3 gives ~20-30 MB/s per
stream), runs mosdepth on the targets (MAPQ >= 5) and baf_extractor.py tumor-only at the
common SNPs in the targets, keeps <id>.cov, <id>.off.cov and <id>.tsv and deletes the BAM.
Resumable. Off-target windows follow doc/preliminary_steps.md: genome minus targets +-400 bp,
50 kb chunks, chunks shorter than 25 kb dropped.
"""
import argparse
import gzip
import os
import random
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor

S3 = "https://depmap-omics-ccle.s3.amazonaws.com/"
HERE = os.path.dirname(os.path.abspath(__file__))
AUTOSOMES = [str(i) for i in range(1, 23)]


def s3_https(url):
    return url.replace("s3://depmap-omics-ccle/", S3)


# ------------------------------------------------------------------ select --
def cmd_select(a):
    import pandas as pd
    d = pd.read_csv(a.inventory)
    w = d[(d.datatype == "wes") & (d.baits == "AGILENT")].copy()
    ids = pd.read_csv(a.seg, sep="\t", usecols=[0]).iloc[:, 0].unique()
    by_key = {}
    for i in ids:
        by_key.setdefault(i.split("_")[0], []).append(i)
    w["key"] = w.cell_line_name_stripped.astype(str).str.upper()
    w["snp6_id"] = w.key.map(lambda k: by_key[k][0] if len(by_key.get(k, [])) == 1 else None)
    exclude = set(a.exclude_normals.split(","))
    normals = w[(w.oncotree_lineage == "Fibroblast") & ~w.key.isin(exclude)].copy()
    normals["role"] = "normal"
    t = w[(w.oncotree_lineage != "Fibroblast") & w.snp6_id.notna()].copy()
    wgs = set(d[d.datatype == "wgs"].model_id)
    t = t[t.model_id.isin(wgs)]  # a WGS exists too: optional second truth later
    # lineage-stratified random draw, proportional to the lineage sizes
    rng = random.Random(a.seed)
    groups = {k: sorted(v.index) for k, v in t.groupby("oncotree_lineage")}
    quota = {k: max(1, round(a.n * len(v) / len(t))) for k, v in groups.items()}
    while sum(quota.values()) > a.n:
        quota[max(quota, key=quota.get)] -= 1
    while sum(quota.values()) < a.n:
        quota[max(groups, key=lambda k: len(groups[k]) - quota[k])] += 1
    pick = []
    for k in sorted(groups):
        pick += rng.sample(groups[k], min(quota[k], len(groups[k])))
    tum = t.loc[sorted(pick)].copy()
    tum["role"] = "tumor"
    cols = ["sample_id", "role", "cell_line_name", "key", "snp6_id", "oncotree_lineage",
            "oncotree_primary_disease", "sex", "model_id", "cram_bam_url", "crai_bai_url", "cram_bam_size"]
    out = pd.concat([normals, tum])[cols]
    out.to_csv(a.out, sep="\t", index=False)
    print(f"{len(normals)} normals, {len(tum)} tumors, {out.cram_bam_size.sum()/1e9:.0f} GB of BAMs")


def chrom_seq(fasta, c):
    seq = subprocess.run(["samtools", "faidx", fasta, c], check=True, capture_output=True, text=True).stdout
    return "".join(seq.split("\n")[1:]).upper()


def gc_of(sub):
    acgt = sum(sub.count(x) for x in "ACGT")
    if acgt < 0.8 * len(sub):
        return None
    return (sub.count("G") + sub.count("C")) / acgt


# --------------------------------------------------------------------- bed --
def cmd_bed(a):
    """Targets = regions covered >= the quantize threshold in a normal exome (the kit BED is
    not distributed with the data), gaps < --merge-gap merged, regions < --min-len dropped."""
    regions = {}
    with gzip.open(a.quantized, "rt") as f:
        for line in f:
            c, s, e, q = line.split()[:4]
            if q.startswith("0:") or c.replace("chr", "") not in AUTOSOMES + ["X", "Y"]:
                continue
            s, e = int(s), int(e)
            r = regions.setdefault(c, [])
            if r and s - r[-1][1] < a.merge_gap:
                r[-1][1] = e
            else:
                r.append([s, e])
    chroms = sorted(regions, key=lambda c: (AUTOSOMES + ["X", "Y"]).index(c.replace("chr", "")))
    n = 0
    with open(a.out, "w") as out:
        for c in chroms:
            seq = chrom_seq(a.fasta, c)
            for s, e in regions[c]:
                if e - s < a.min_len:
                    continue
                gc = gc_of(seq[s:e])
                if gc is None:
                    continue
                out.write(f"{c}\t{s}\t{e}\t{gc:.3f}\n")
                n += 1
    print(f"{n} targets")


def cmd_offbed(a):
    targets = {}
    for line in open(a.bed):
        c, s, e = line.split()[:3]
        targets.setdefault(c, []).append((max(0, int(s) - a.offset), int(e) + a.offset))
    lengths = dict(l.split()[:2] for l in open(a.fasta + ".fai"))
    n = 0
    with open(a.out, "w") as out:
        for c in ["chr" + x for x in AUTOSOMES + ["X", "Y"]]:
            seq = chrom_seq(a.fasta, c)
            free, pos = [], 0
            for s, e in sorted(targets.get(c, [])) + [(int(lengths[c]), int(lengths[c]))]:
                if s > pos:
                    free.append((pos, s))
                pos = max(pos, e)
            for s, e in free:
                for cs in range(s, e, a.window):
                    ce = min(e, cs + a.window)
                    if ce - cs < a.min_len:
                        continue
                    gc = gc_of(seq[cs:ce])
                    if gc is None:
                        continue
                    out.write(f"{c}\t{cs}\t{ce}\t{gc:.3f}\n")
                    n += 1
    print(f"{n} off-target windows")


# ----------------------------------------------------------------- extract --
def download(url, path, size, streams, tries=4):
    step = size // streams + 1
    for attempt in range(tries):
        procs, parts = [], []
        for i in range(streams):
            lo, hi = i * step, min(size - 1, (i + 1) * step - 1)
            p = f"{path}.part{i}"
            parts.append(p)
            procs.append(subprocess.Popen(["curl", "-sSf", "--retry", "5", "-r", f"{lo}-{hi}", "-o", p, url]))
        ok = all(p.wait() == 0 for p in procs)
        if ok and sum(os.path.getsize(p) for p in parts) == size:
            with open(path, "wb") as o:
                for p in parts:
                    with open(p, "rb") as f:
                        while True:
                            b = f.read(1 << 24)
                            if not b:
                                break
                            o.write(b)
                    os.remove(p)
            return
        time.sleep(10 * 2 ** attempt)
    raise RuntimeError(f"download failed: {url}")


def extract_one(row, a, bed3, offbed3):
    sid = row["sample_id"]
    cov_out = os.path.join(a.outdir, sid + ".cov")
    off_out = os.path.join(a.outdir, sid + ".off.cov")
    baf_out = os.path.join(a.outdir, sid + ".tsv")
    if all(os.path.exists(p) for p in (cov_out, off_out, baf_out)):
        return f"{sid}\tdone before"
    t0 = time.time()
    with tempfile.TemporaryDirectory(dir=a.tmp) as td:
        bam = os.path.join(td, "x.bam")
        download(s3_https(row["cram_bam_url"]), bam, int(row["cram_bam_size"]), a.streams)
        subprocess.run(["curl", "-sSf", "--retry", "5", "-o", bam + ".bai", s3_https(row["crai_bai_url"])], check=True)
        t1 = time.time()
        for bed, out in ((bed3, cov_out), (offbed3, off_out)):
            pre = os.path.join(td, "m")
            subprocess.run(["mosdepth", "-n", "-x", "-Q", "5", "-t", str(a.threads), "-b", bed, pre, bam],
                           check=True)
            with gzip.open(pre + ".regions.bed.gz", "rt") as f, open(out + ".part", "w") as o:
                for line in f:
                    o.write(line)
            os.replace(out + ".part", out)
        if not os.path.exists(baf_out):
            subprocess.run([sys.executable, os.path.join(HERE, "..", "baf_extractor.py"), "tumor-only",
                            "--panel", a.panel, "--tumor-bam", bam, "--bed", bed3, "--no-igv",
                            "--out", baf_out + ".part.tsv"], check=True, capture_output=True)
            os.replace(baf_out + ".part.tsv", baf_out)
    return f"{sid}\t{row['role']}\t{int(row['cram_bam_size'])/1e9:.1f} GB\tdownload {t1-t0:.0f} s\ttotal {time.time()-t0:.0f} s"


def cmd_extract(a):
    import pandas as pd
    os.makedirs(a.outdir, exist_ok=True)
    rows = pd.read_csv(a.samples, sep="\t").to_dict("records")
    bed3s = []
    for src, name in ((a.bed, ".targets3.bed"), (a.offbed, ".offtarget3.bed")):
        bed3s.append(os.path.join(a.tmp or tempfile.gettempdir(), name))
        with open(src) as f, open(bed3s[-1], "w") as o:
            for line in f:
                o.write("\t".join(line.split()[:3]) + "\n")
    with ThreadPoolExecutor(a.workers) as ex:
        for msg in ex.map(lambda r: extract_one(r, a, *bed3s), rows):
            print(msg, flush=True)


# ------------------------------------------------------------------- merge --
def cmd_merge(a):
    import pandas as pd
    s = pd.read_csv(a.samples, sep="\t")
    bed = [l.split()[:3] for l in open(a.bed)]
    for out in (a.out,):
        names, cols = [], []
        for sid in s.sample_id:
            p = os.path.join(a.covdir, sid + a.suffix)
            if not os.path.exists(p):
                continue
            vals = {}
            for line in open(p):
                c, st, e, v = line.rstrip("\n").split("\t")
                vals[(c, st, e)] = v
            names.append(sid)
            cols.append([vals.get(tuple(b), "0") for b in bed])
        with open(out, "w") as o:
            o.write("chr\tstart\tend\t" + "\t".join(names) + "\n")
            for i, b in enumerate(bed):
                o.write("\t".join(b) + "\t" + "\t".join(c[i] for c in cols) + "\n")
        print(f"{out}: {len(names)} samples")


# ------------------------------------------------------------------- truth --
def cmd_truth(a):
    """SNP6 segments of the selected tumors lifted to hg38 (both ends lifted; a segment
    whose ends land on different chromosomes or in the wrong order is dropped)."""
    import pandas as pd
    from pyliftover import LiftOver
    lo = LiftOver(a.chain)
    s = pd.read_csv(a.samples, sep="\t")
    s = s[s.snp6_id.notna()]
    id2s = dict(zip(s.snp6_id, s.sample_id))
    seg = pd.read_csv(a.seg, sep="\t")
    seg = seg[seg.ID.isin(id2s)]
    n_drop = 0
    with open(a.out, "w") as o:
        o.write("sample\tsnp6_id\tchr\tstart\tend\tnum_mark\tlog2\n")
        for r in seg.itertuples(index=False):
            c = "chr" + str(r[1]).replace("23", "X")
            x = lo.convert_coordinate(c, int(r[2]) - 1)
            y = lo.convert_coordinate(c, int(r[3]) - 1)
            if not x or not y or x[0][0] != c or y[0][0] != c or y[0][1] <= x[0][1]:
                n_drop += 1
                continue
            o.write(f"{id2s[r[0]]}\t{r[0]}\t{c}\t{x[0][1]}\t{y[0][1] + 1}\t{r[4]}\t{r[5]}\n")
    print(f"dropped {n_drop} segments in liftover")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = p.add_subparsers(dest="cmd", required=True)
    x = sp.add_parser("select")
    x.add_argument("--inventory", required=True)
    x.add_argument("--seg", required=True)
    x.add_argument("--n", type=int, default=100)
    x.add_argument("--seed", type=int, default=1)
    x.add_argument("--exclude-normals", default="HS729", help="fibroblast lines with array CNAs")
    x.add_argument("--out", required=True)
    x = sp.add_parser("bed")
    x.add_argument("--quantized", required=True)
    x.add_argument("--fasta", required=True)
    x.add_argument("--merge-gap", type=int, default=50)
    x.add_argument("--min-len", type=int, default=80)
    x.add_argument("--out", required=True)
    x = sp.add_parser("offbed")
    x.add_argument("--bed", required=True)
    x.add_argument("--fasta", required=True)
    x.add_argument("--offset", type=int, default=400)
    x.add_argument("--window", type=int, default=50000)
    x.add_argument("--min-len", type=int, default=25000)
    x.add_argument("--out", required=True)
    x = sp.add_parser("extract")
    x.add_argument("--offbed", required=True)
    x.add_argument("--samples", required=True)
    x.add_argument("--bed", required=True)
    x.add_argument("--panel", required=True)
    x.add_argument("--outdir", required=True)
    x.add_argument("--tmp", default=None)
    x.add_argument("--workers", type=int, default=2)
    x.add_argument("--streams", type=int, default=6)
    x.add_argument("--threads", type=int, default=2)
    x = sp.add_parser("merge")
    x.add_argument("--samples", required=True)
    x.add_argument("--bed", required=True)
    x.add_argument("--covdir", required=True)
    x.add_argument("--suffix", default=".cov")
    x.add_argument("--out", required=True)
    x = sp.add_parser("truth")
    x.add_argument("--seg", required=True)
    x.add_argument("--samples", required=True)
    x.add_argument("--chain", required=True)
    x.add_argument("--out", required=True)
    a = p.parse_args()
    {"select": cmd_select, "bed": cmd_bed, "offbed": cmd_offbed, "extract": cmd_extract, "merge": cmd_merge, "truth": cmd_truth}[a.cmd](a)


if __name__ == "__main__":
    main()
