# ClinCNV on real data: tumor-only somatic CNAs in 100 cancer cell line exomes

*Interim report (2026-12-13). The comparison with on-target-only calling is still running and will be added as a short paragraph.*

This report answers one question: **if a tumor exome is sequenced without a matched normal, how well do ClinCNV's
tumor-only calls match an independent measurement of the same tumor's copy number?**

No open-access tumor-normal exome pairs with an independent answer key could be found, so we used cancer cell lines. For
the answer key we used SNP arrays of the same cell lines: arrays measure copy number with a different technology, so
they are independent of the sequencing data.

## In short

- **Large CNAs are found reliably.** Of the array CNAs spanning 300 or more exome targets (roughly an arm or more),
  ClinCNV finds **95% of gains and 87% of losses** (same numbers with the corrected answer key). Of the CNAs spanning 100-300 targets, 88% and 77-81%.
- **Over the whole genome**, ClinCNV gets the direction (gain or loss) right for **93% of the array-gained** and
  **84% of the array-lost** exome targets.
- **Calls with a tumor cell fraction of 0.3 or more are mostly right**: 91-96% of such gains and 60-77% of such losses
  agree with the array. Calls below 0.3 are mostly noise (see "Low-level calls" below).
- **Purity is right**: ClinCNV finds a main clone at 0.88-1.0 in all 100 cell lines (ABSOLUTE from the arrays: 0.90-1.0).
- **The weak point is the copy level that counts as "2 copies" in tumors that are not near-diploid.** For near-diploid
  lines ClinCNV picks the right level in 95% of cases, for near-triploid lines in 32%, for near-tetraploid lines never.
  Without a normal sample, coverage and allele frequencies alone often can't tell a triploid genome with losses from a
  diploid genome with gains.
- **The whole genome doubling (WGD) hint in the output header does not work yet in tumor-only mode**: it fires for 90% of
  doubled lines but also for 63% of lines without doubling. The cause is known (a fixable counting error, see below).

## The data

| | What it is | Number |
|---|---|---|
| Tumors | CCLE cancer cell lines, Agilent exome capture, aligned BAMs (hg38) from the open DepMap/CCLE AWS bucket. Drawn at random within lineages (17 lymphoid, 11 myeloid, 9 lung, 6 each uterus, stomach/esophagus, ovary, ...), only lines with an array profile | 100 |
| Background | Non-cancerous fibroblast lines sequenced with the same kit (one line with array CNAs was left out) | 26 |
| Answer key | CCLE 2012 Affymetrix SNP6 array segments (cBioPortal, `cellline_ccle_broad`), lifted from hg19 to hg38 | 100 tumors |
| Purity, ploidy, WGD | ABSOLUTE estimates from the same SNP6 arrays (cBioPortal, `ccle_broad_2019`) | 99 tumors |

ClinCNV 2.0 ran in tumor-only mode (`--onlyTumor`) on all 126 samples together, with default settings, on-target coverage
of 153,193 exome targets, off-target coverage in 50 kb windows (48,178 windows) and B-allele frequencies at common SNPs
(gnomAD AF >= 1%, about 240,000 sites in the targets). The exome target list was derived from fibroblast coverage
because the capture kit file is not distributed with the data.

## How calls were compared with the arrays

Each exome target on chromosomes 1-22 gets a state from the array (gain, loss or no change, with a threshold of 0.2 in
log2 ratio) and a state from ClinCNV (copy number above, below or equal to 2). Two measures:

- **Found** (recall): array gains and losses that ClinCNV calls in the same direction. Counted per target, and per array
  CNA (a CNA counts as found when at least half of its targets are called).
- **Confirmed** (precision): ClinCNV calls whose targets lie in an array change in the same direction (at least 0.1 in
  log2 ratio, a looser threshold because array ratios are compressed).

An array only measures relative copy number: its log2 ratio 0 is the average copy level of the tumor, not 2 copies.
ClinCNV instead decides which level is 2 copies. To score the calls independently of that decision, the array profile is
shifted so that 0 is the level ClinCNV calls 2 copies. Whether that decision itself was right is checked separately
against ABSOLUTE ploidy (see "Which level is 2 copies").

### Two numbers for every result

1. **All array CNAs**: every array CNA counts, as if the arrays were perfect.
2. **Confirmed by coverage**: array CNAs that leave no trace in the exome coverage of that tumor (coverage ratio against
   the fibroblasts moves by less than 0.05 in log2, or the other way) are left out. The arrays were made around 2012,
   the exomes later, and cell lines change in culture, so some array CNAs are no longer in the sequenced cells. This
   removed 7% of array losses and 8% of array gains of 10 or more targets.

## Results

| | Gains: all array CNAs | Gains: confirmed | Losses: all array CNAs | Losses: confirmed |
|---|---|---|---|---|
| Array-changed targets called in the same direction | 93% | 93% | 84% | 84% |
| Array CNAs of 10 or more targets found | 3,191/4,161 (77%) | 3,147/3,833 (82%) | 1,475/2,245 (66%) | 1,471/2,086 (71%) |
| ClinCNV calls confirmed by the array | 76% of 20,248 calls | | 69% of 7,795 calls | |
| Called targets confirmed by the array | 65% | | 83% | |

### By size

| Array CNA size (exome targets) | Gains found: all | Gains found: confirmed | Losses found: all | Losses found: confirmed |
|---|---|---|---|---|
| 1-9 | 27% of 1,598 | 31% of 1,115 | 10% of 2,646 | 13% of 1,814 |
| 10-30 | 40% of 867 | 48% of 682 | 37% of 724 | 43% of 619 |
| 31-100 | 60% of 738 | 70% of 604 | 62% of 348 | 68% of 313 |
| 101-300 | 88% of 508 | 89% of 503 | 77% of 293 | 81% of 280 |
| more than 300 | 95% of 2,048 | 95% of 2,044 | 87% of 880 | 88% of 874 |

The results table counts array CNAs of 10 or more targets only; the smaller ones are listed here. CNAs of fewer than 10 targets
are below ClinCNV's default minimum length for somatic calls (`--lengthS 9`) and are often single array probes in
regions with few exome targets, so they are expected to be missed.

### Precision by tumor cell fraction of the call

| Call cell fraction | Gains confirmed | Losses confirmed |
|---|---|---|
| up to 0.2 | 33% of 3,861 | 33% of 267 |
| 0.2-0.3 | 58% of 2,319 | 41% of 384 |
| 0.3-0.5 | 84% of 4,339 | 60% of 2,195 |
| 0.5-0.8 | 91% of 4,303 | 76% of 1,588 |
| 0.8-1.0 | 96% of 5,426 | 77% of 3,107 |

Keeping only calls with a cell fraction above 0.3 leaves 210 calls per tumor (instead of 278), of which 91% of gains and
72% of losses are confirmed.

### Low-level calls, seen in the fibroblasts

The 26 fibroblast lines have flat array profiles. ClinCNV still makes 186 autosomal calls per fibroblast line, almost all
low-level gains with a cell fraction of 0.15-0.25 covering whole arms. Only 63 calls per line have a cell fraction of 0.3
or more, and they cover 1.6% of the genome. Female lines also get subclonal chrX losses, which may be real (loss of one X
is common in cultured cells). In the tumors, calls of this kind are the low-level calls that the arrays don't confirm. A
change of 15-20% of cells is also below what the arrays can show, so some of them may be real, but the fibroblasts
suggest most are noise from batch differences between samples.

## Examples

Good agreement (top of each pair: array; bottom: ClinCNV total copy number; faint lines are subclonal calls):

![Good agreement](images/real_data_tumor_only_good_examples.png)

Poor agreement. The profiles have the same shape, but ClinCNV splits arm-level changes into many pieces with different
copy numbers and cell fractions, adds very short homozygous deletions (HCC4006), and in MCAS calls the array's gains as
subclonal:

![Poor agreement](images/real_data_tumor_only_problem_examples.png)

## Which level is 2 copies

ABSOLUTE ploidy from the arrays gives the true average copy number of each line. ClinCNV's ploidy (from its clonal calls,
cell fraction >= 0.8) is within 0.5 of it for:

| ABSOLUTE ploidy | Lines | ClinCNV ploidy within 0.5 |
|---|---|---|
| below 2.5 (near-diploid) | 56 | 95% |
| 2.5-3.5 (near-triploid) | 31 | 32% |
| above 3.5 (near-tetraploid) | 12 | 0% |

In near-triploid lines, ClinCNV moved its baseline down to the true 2-copy level in half of the cases (from the
allele-balanced arms, as designed); in the others it kept the median level, so 3 copies were reported as 2 and every
call is shifted by one copy. The calls then still point in the right direction relative to the rest of the genome, which
is why the CNA scores above are not affected. Near-tetraploid lines look like diploid lines in coverage and allele
frequencies; only `--WGD` can tell ClinCNV that a tumor is doubled.

If the array profile were simply centred on its median instead (the usual way to read an array), loss recall would drop
from 84% to 54% of targets: in the near-triploid lines where ClinCNV correctly moved its baseline, the median-centred array
would make ClinCNV look wrong. That's why the main scoring uses ClinCNV's own baseline.

## Whole genome doubling hint

The `##WGD evidence` line in the output header lists the Bielski criterion (major copy number >= 2 on more than half of
the autosomes), the LOH fraction and the ploidy. ABSOLUTE found at least one genome doubling in 50 of the 99 lines.

| Hint | Doubled lines flagged | Lines without doubling flagged |
|---|---|---|
| Bielski criterion met (as printed now) | 45/50 (90%) | 31/49 (63%) |
| LOH fraction > 0.5 | 13/50 | 6/49 |
| ploidy > 2.7 | 26/50 | 20/49 |
| Bielski criterion from clonal calls only (cell fraction >= 0.8) | 4/50 | 0/49 |

The printed Bielski criterion and ploidy count every call as if it were clonal: a subclonal gain at a cell fraction of
0.17 (copy number 2.17) counts as 3 copies. The code comment says these values are for the main clone, so this is a bug.
Counted on clonal calls only, the criterion is never wrong but almost never fires, because a doubled tumor in tumor-only
mode is usually read as diploid (see above). In short: the hint can't separate doubled from non-doubled tumors in
tumor-only mode at the moment.

## Raw computational requirements

Approximations; "1 thread" means sequential.

| Step | Cloud container (Intel Xeon 2.1 GHz, 4 cores, 15 GB) |
|---|---|
| Download one exome BAM (5-15 GB, 6 parallel range requests) | about 1 min (120 MB/s) |
| Coverage of targets and off-target windows (mosdepth) | about 1 min CPU per BAM |
| B-allele frequencies at 240,000 common SNPs (baf_extractor.py, pysam) | about 4 min CPU per BAM |
| All 126 BAMs, 4 in parallel | about 5 h |
| ClinCNV tumor-only, 126 samples, 1 thread | about 2.5 h (about 1 min per sample after 2.5 min of normalisation) |
| ClinCNV peak memory, 1 thread | 9-14 GB |

With 2 or 4 threads ClinCNV ran out of the 15 GB of memory. Even with 1 thread, memory grows from sample to sample
and some tumors need more than 14 GB at their peak, so the run restarted itself about 10 times. Each restart skips the samples
already called.

## Files

Coverage tables, BAF files, target lists and the array answer key are in the project files under `tumor-only-benchmark/`.
Scripts: `helper_scripts/real_data/ccle_tumor_only.py` (sample selection, target list, download and extraction, answer
key), `score_tumor_only.py` (scoring), `tumor_only_report.py` (purity, ploidy, WGD and the genome plots).
