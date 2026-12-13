# ClinCNV on real data: tumor-only somatic CNAs in 100 cancer cell line exomes

This report answers one question: **if a tumor exome is sequenced without a matched normal, how well do ClinCNV's
tumor-only calls match an independent measurement of the same tumor's copy number?**

No open-access tumor-normal exome pairs with an independent answer key could be found, so we used cancer cell lines. For
the answer key we used SNP arrays of the same cell lines: arrays measure copy number with a different technology, so
they are independent of the sequencing data. **The arrays are tumor-only too**: CCLE ran no matched normal for the cell
lines, and the array copy numbers are relative to a pool of unrelated normal arrays. So the answer key has the same
blind spot as ClinCNV: neither knows for sure which copy level of a tumor is "2 copies" (see "Which level is 2 copies").

## In short

- **Large CNAs are found reliably.** Of the array CNAs spanning more than 300 exome targets (roughly an arm or more),
  ClinCNV finds **98% of gains and 91% of losses**. Of the CNAs spanning 100-300 targets, 90% and 82-85%.
- **Over the whole genome**, ClinCNV gets the direction (gain or loss) right for **97% of the array-gained** and
  **92% of the array-lost** exome targets.
- **Calls with a tumor cell fraction of 0.3 or more are right**: 97% of such gains and 86% of such losses agree with the
  array. Calls below 0.3 are mostly noise (see "Low-level calls").
- **Use on-target coverage only, or off-target windows of 100 kb with known CNV regions masked.** Both give the
  numbers above. Off-target windows of 50 kb without masking find no more CNAs, but triple the number of calls and add
  noise: precision of losses drops from 81% to 69%.
- **Purity is right**: ClinCNV finds a main clone at 0.88-1.0 in 96 of 100 cell lines (ABSOLUTE from the arrays: 0.90-1.0).
- **The weak point is the copy level that counts as "2 copies" in tumors that are not near-diploid.** ClinCNV picks the
  right level for 95% of near-diploid lines, 39% of near-triploid lines and no near-tetraploid line. Two new tools help
  here: the `##Triploid evidence` warning with the `--triploid` flag, and the `##Baseline likelihoods` line (see below and
  [Working with non-diploid tumors](../nondiploid_tumors/README.md)).
- **The WGD hint now rarely gives false alarms**: after the fix (PR #49), the Bielski criterion fires in 2 of 49 lines
  without doubling, but also only in 11 of 50 doubled lines. In tumor-only mode a doubled tumor usually looks diploid.

## The data

| | What it is | Number |
|---|---|---|
| Tumors | CCLE cancer cell lines, Agilent exome capture, aligned BAMs (hg38) from the open DepMap/CCLE AWS bucket. Drawn at random within lineages (17 lymphoid, 11 myeloid, 9 lung, 6 each uterus, stomach/esophagus, ovary, ...), only lines with an array profile | 100 |
| Background | Non-cancerous fibroblast lines sequenced with the same kit (one line with array CNAs was left out) | 26 |
| Answer key | CCLE 2012 Affymetrix SNP6 array segments (cBioPortal, `cellline_ccle_broad`), lifted from hg19 to hg38. Tumor-only arrays, normalised against a pool of normal arrays | 100 tumors |
| Raw array data | SNP6 CEL files of the same arrays (GEO GSE36139), processed with crlmm into log R ratio and BAF for the per-tumor pages | 98 tumors |
| Purity, ploidy, WGD | ABSOLUTE estimates from the same SNP6 arrays (cBioPortal, `ccle_broad_2019`) | 99 tumors |

ClinCNV 2.0 ran in tumor-only mode (`--onlyTumor`) on all 126 samples together, with default settings, on 153,193 exome
targets and B-allele frequencies at common SNPs (gnomAD AF >= 1%, about 240,000 sites in the targets). It ran three
times, with different off-target coverage:

| Setup | Off-target coverage |
|---|---|
| **On-target only** (main results) | none |
| **100 kb, masked** | 100 kb windows between targets; windows overlapping common CNV regions or segmental duplications are removed |
| 50 kb | 50 kb windows between targets (48,178 windows), nothing removed |

The exome target list was derived from fibroblast coverage because the capture kit file is not distributed with the data.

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

On-target only (main setup):

| | Gains: all array CNAs | Gains: confirmed | Losses: all array CNAs | Losses: confirmed |
|---|---|---|---|---|
| Array-changed targets called in the same direction | 97% | 97% | 92% | 92% |
| Array CNAs of 10 or more targets found | 3,171/4,092 (77%) | 3,122/3,761 (83%) | 1,516/2,266 (67%) | 1,511/2,104 (72%) |
| ClinCNV calls confirmed by the array | 78% of 7,393 calls | | 81% of 2,274 calls | |
| Called targets confirmed by the array | 65% | | 81% | |

### On-target only, masked 100 kb off-target, or 50 kb off-target?

| | On-target only | + 100 kb masked | + 50 kb |
|---|---|---|---|
| Array-gained targets called (all / confirmed) | 97% / 97% | 97% / 97% | 93% / 93% |
| Array-lost targets called | 92% / 92% | 92% / 92% | 84% / 84% |
| Array gains of 10+ targets found | 77% / 83% | 77% / 83% | 77% / 82% |
| Array losses of 10+ targets found | 67% / 72% | 68% / 73% | 66% / 71% |
| Gain calls confirmed | 78% of 7,393 | 78% of 7,502 | 76% of 20,248 |
| Loss calls confirmed | 81% of 2,274 | 80% of 2,356 | 69% of 7,795 |
| Calls per tumor (with array data) | 97 | 99 | 280 |
| Calls per fibroblast line | 98 | 97 | 186 |

Masked 100 kb windows give the same result as on-target coverage alone, with slightly more losses found. Unmasked 50 kb
windows are too noisy in exomes: each window has little coverage, and polymorphic CNV regions between targets look like
CNAs. This is why the main results use on-target coverage only.

### By size (on-target only)

| Array CNA size (exome targets) | Gains found: all | Gains found: confirmed | Losses found: all | Losses found: confirmed |
|---|---|---|---|---|
| 1-9 | 24% | 28% | 7% | 9% |
| 10-30 | 38% | 45% | 33% | 38% |
| 31-100 | 61% | 71% | 62% | 68% |
| 101-300 | 90% | 90% | 82% | 85% |
| more than 300 | 98% | 98% | 91% | 91% |

The results table counts array CNAs of 10 or more targets only; the smaller ones are listed here. CNAs of fewer than 10
targets are below ClinCNV's default minimum length for somatic calls (`--lengthS 9`) and are often single array probes in
regions with few exome targets, so they are expected to be missed.

### Precision by tumor cell fraction of the call (on-target only)

| Call cell fraction | Gains confirmed | Losses confirmed |
|---|---|---|
| up to 0.2 | 21% of 1,237 | 30% of 159 |
| 0.2-0.3 | 56% of 1,063 | 56% of 140 |
| 0.3-0.5 | 93% of 1,031 | 79% of 537 |
| 0.5-0.8 | 97% of 1,756 | 81% of 480 |
| 0.8-1.0 | 98% of 2,306 | 93% of 924 |

Keeping only calls with a cell fraction of 0.3 or more leaves 71 calls per tumor (instead of 97), of which 97% of gains and
86% of losses are confirmed.

### Low-level calls, seen in the fibroblasts

The 26 fibroblast lines have flat array profiles. With on-target coverage only, ClinCNV still makes 98 autosomal calls per
fibroblast line (186 with 50 kb off-target windows), almost all low-level gains with a cell fraction of 0.15-0.25 covering
whole arms. Only 38 calls per line have a cell fraction of 0.3 or more, and they cover 1.0% of the genome (64 calls and
1.6% with 50 kb windows). The masked 100 kb run gives the same as on-target only (97 and 38 calls). Female lines also get
subclonal chrX losses, which may be real (loss of one X is common in cultured cells). In the tumors, calls of this kind
are the low-level calls that the arrays don't confirm. A change of 15-20% of cells is also below what the arrays can show,
so some of them may be real, but the fibroblasts suggest most are noise from batch differences between samples.

## Every tumor, array next to exome

One page per tumor shows the array (log R ratio, BAF, allele-specific copy number from an ASCAT-like fit with ABSOLUTE's
purity and ploidy) above the exome (coverage, BAF, ClinCNV's allele-specific copy number, on-target only), in the style of
Fig. 4 of [this ASCAT benchmark preprint](https://www.biorxiv.org/content/10.1101/837971v1.full). All 98 pages, best
agreement first, are in the project files (`tumor-only-benchmark/per_tumor_array_vs_clincnv.pdf`). Three examples:

The best agreement (SNU-626). Note that ABSOLUTE calls this line near-triploid with one genome doubling, while ClinCNV
reads its most common level as 1/1: every ClinCNV copy number is one lower than the array's.

![SNU-626](images/real_data_tumor_only_fig4_SNU-626.png)

A near-triploid line (SNU-213) where the arms at the most common level have BAF around 0.33/0.67: this is what the
`##Triploid evidence` warning looks for.

![SNU-213](images/real_data_tumor_only_fig4_SNU-213.png)

The worst agreement (G-401). The array is flat; ClinCNV calls a chr7p gain (seen in the exome coverage, so likely gained
in culture after the array) and many low-level subclonal gains, the noise also seen in the fibroblasts.

![G-401](images/real_data_tumor_only_fig4_G-401.png)

## Which level is 2 copies

ABSOLUTE ploidy from the arrays gives the true average copy number of each line. ClinCNV's ploidy (from its clonal calls,
cell fraction >= 0.8, masked 100 kb run) is within 0.5 of it for:

| ABSOLUTE ploidy | Lines | ClinCNV ploidy within 0.5 |
|---|---|---|
| below 2.5 (near-diploid) | 56 | 95% |
| 2.5-3.5 (near-triploid) | 31 | 39% |
| above 3.5 (near-tetraploid) | 12 | 0% |

In near-triploid lines, ClinCNV moves its baseline down to the true 2-copy level when it finds allele-balanced arms below
the median level; in the others it keeps the median level, so 3 copies are reported as 2 and every call is shifted by one
copy. The calls then still point in the right direction relative to the rest of the genome, which is why the CNA scores
above are not affected. Near-tetraploid lines look like diploid lines in coverage and allele frequencies; only `--WGD`
can tell ClinCNV that a tumor is doubled.

If the array profile were simply centred on its median instead (the usual way to read an array), loss recall would drop
from 84% to 54% of targets (50 kb run): in the near-triploid lines where ClinCNV correctly moved its baseline, the
median-centred array would make ClinCNV look wrong. That's why the main scoring uses ClinCNV's own baseline.

### The triploid warning and `--triploid`

When most arms at the median coverage level are allele-imbalanced with |BAF - 0.5| of 0.13-0.21 (the 1/3 vs 2/3 of a 2/1
state at high purity), the `##Triploid evidence` header line says "a triploid (2/1) baseline is suspected, try to rerun
with --triploid flag!". The rerun with `--triploid` then takes the median level as 2/1. In the 83 tumors that have this
line:

| ABSOLUTE ploidy | Lines | Warning fired | Baseline already moved down by ClinCNV |
|---|---|---|---|
| near-diploid | 48 | 3 (6%) | 35 |
| near-triploid | 24 | 7 (29%) | 16 |
| near-tetraploid | 11 | 4 | 3 |

So the warning is rarely wrong for diploid lines, and in near-triploid lines it mostly fires where ClinCNV could not fix
the baseline itself. Rerun with `--triploid`, SF-295 went from ploidy 2.00 to 3.05 and SNU-213 from 2.00 to 3.00
(ABSOLUTE: 3.13 and 3.01).

The newer `##Baseline likelihoods` line compares the 1/1, 2/1 and 2/2 readings of the baseline after calling. On four test
lines it chose 2/1 for SF-295, SNU-213 and RD-ES by a wide margin (more than 2,900 in -2 log-likelihood) and was undecided
between 1/1 and 2/2 for the diploid SNG-M (2/2 ahead by 15, within the range that only the priors decide). Without a
normal sample there are no somatic SNVs, and then 1/1 and 2/2 can't be told apart. How it works and its results on 26
simulated tumors: [Working with non-diploid tumors](../nondiploid_tumors/README.md).

## Whole genome doubling hint

The `##WGD evidence` line in the output header lists the Bielski criterion (major copy number >= 2 on more than half of
the autosomes), the LOH fraction and the ploidy. ABSOLUTE found at least one genome doubling in 50 of the 99 lines.

| Bielski criterion in the header | Doubled lines flagged | Lines without doubling flagged |
|---|---|---|
| before PR #49 (every call counted as clonal) | 45/50 (90%) | 31/49 (63%) |
| now (clonal calls only, cell fraction >= 0.8) | 11/50 (22%) | 2/49 (4%) |

Before the fix, a subclonal gain at a cell fraction of 0.17 (copy number 2.17) counted as 3 copies, so the hint fired for
almost every tumor. Now it is rarely wrong, but it seldom fires, because a doubled tumor in tumor-only mode is usually
read as diploid (see above).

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

Coverage tables, BAF files, target lists, the array answer key and the per-tumor pages are in the project files under
`tumor-only-benchmark/`. Scripts: `helper_scripts/real_data/ccle_tumor_only.py` (sample selection, target list, download
and extraction, answer key), `score_tumor_only.py` (scoring), `tumor_only_report.py` (purity, ploidy, WGD, genome plots
and the per-tumor pages, `fig4`).
