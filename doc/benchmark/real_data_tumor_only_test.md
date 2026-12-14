# ClinCNV on real data: tumor-only somatic CNAs in 100 cancer cell line exomes

**If you sequence a tumor exome without a matched normal, what can ClinCNV's tumor-only mode tell you?** We ran it on
100 cancer cell line exomes from CCLE and compared every call with SNP arrays of the same cell lines, an independent
measurement made with a different technology. Twenty-six non-cancerous fibroblast exomes from the same capture kit
served as the normal background (no matched normals).

## What to expect

![What to expect](images/real_data_tumor_only_summary.png)

*(a) Share of array CNAs that ClinCNV finds, by CNA size in exome targets; solid lines count only CNAs confirmed by the
exome coverage, dashed lines all array CNAs. (b) Share of ClinCNV calls confirmed by the array, by the fraction of cells
that carry the call. (c) ClinCNV gain and loss calls per tumor (left bar) and per normal fibroblast line (right bar) with
three coverage setups. Tumor calls are split into calls confirmed by the array (dark green), likely germline calls
(purple: at loci called in at least two fibroblast lines) and calls not confirmed (light green). The fibroblast arrays
are flat, so their calls are likely germline (purple) or unconfirmed (light grey). The white text gives the confirmed
calls per tumor and the array CNAs they fall on. (d) One dot per cell line: ABSOLUTE's purity (x) against ClinCNV's main clone
(y), with a small jitter because 66 cell lines sit at 1.0 / 1.0. (e) The three header lines of KYSE-30's `_cnvs.tsv`
output; ClinCNV's advice is highlighted and the blue notes explain each line.*

- **Large CNAs are found reliably (a).** ClinCNV finds **98% of gains and 90% of losses** that span more than 300 exome
  targets (about an arm or more), and 88% and 82% of those spanning 100-300 targets. Over the whole genome it gets the
  direction right for **97% of array-gained** and **91% of array-lost** exome targets.
- **Calls present in at least 30% of the cells are right (b).** 96% of such gains and 85% of such losses agree with the
  array. Calls in fewer cells are mostly noise: the flat fibroblasts get them too.
- **On-target coverage is enough (c).** Adding 100 kb off-target windows with known CNV regions masked gives the same
  result. Unmasked 50 kb windows triple the number of calls without finding more CNAs: the confirmed calls rise from 74
  to 204 per tumor, but they fall on the same 47 array CNAs, cut into smaller pieces, while unconfirmed tumor calls and
  fibroblast calls triple.
- **Purity is right (d).** Cell lines are nearly pure, and ClinCNV finds a main clone at 0.95-1.0 in 94 of the 99 cell
  lines with an ABSOLUTE estimate (ABSOLUTE: 96 of 99, the rest 0.90-0.93). Four of the five cell lines below 0.88
  (MOLM-16, NB-4, SIG-M5, SW579) are polyploid by karyotype or by the other tools; without a matched normal ClinCNV
  explains part of their genome as a second clone.
- **Ploidy needs a look at the header (e).** ClinCNV picks the right "2 copies" level for near-diploid tumors. In
  near-triploid tumors the default run often reads 3 copies as 2. The output header tells you when this happened for
  23 of 27 near-triploid cell lines, and rerunning with `--triploid` fixes almost every such tumor (see
  [Ploidy](#ploidy-which-level-is-2-copies)). In KYSE-30 (near-triploid by karyotype and ABSOLUTE) both
  `##Triploid evidence` and `##Baseline likelihoods` advise `--triploid`; rerun with it, KYSE-30 goes from ploidy 2.05
  to 3.02 (karyotype 3.04). `##WGD evidence` would end with "whole genome duplication is suspected, try to rerun with
  WGD flag!" if it suspected a doubled genome; here its criteria are not met.

## Tips for tumor-only calling

1. **Use a normal background from the same capture kit**, as many samples as you have (here 26 fibroblast cell lines).
2. **Use on-target coverage only**, or add off-target windows of 100 kb with common CNV regions and segmental
   duplications masked. Avoid small unmasked off-target windows in exomes.
3. **Trust calls by their clonality.** The `Purity` column is the fraction of cells carrying a call. Calls at 0.3 or
   more are 94-98% right for gains and 75-93% for losses. Below 0.3 they are mostly batch noise, so filter them out
   unless you look for small subclones.
4. **Read the `##Triploid evidence` and `##Baseline likelihoods` header lines.** When either one advises
   `--triploid`, rerun with it. The advice is reliable: all 14 karyotyped cell lines that got it from
   `##Baseline likelihoods` are non-diploid.
5. **A doubled genome (2/2) looks like a diploid one without a matched normal.** If you suspect WGD, use `--WGD` or,
   better, a tumor-normal run with somatic SNVs.

## What the calls look like

One page per tumor shows the array (log R ratio, BAF, allele-specific copy number from an ASCAT-like fit with
ABSOLUTE's purity and ploidy) above the exome, in the style of Fig. 4 of the
[ClinCNV preprint](https://www.biorxiv.org/content/10.1101/837971v1.full). The exome coverage is drawn as raw copy
number (2 x the ratio to the run's baseline, not corrected for ploidy), as in ClinCNV's IGV tracks. ClinCNV's calls sit
on it at the raw levels they predict: the thick line is the total copy number, the thin line the major allele and the
dashed line the minor allele. Colours are those of IGV `.seg` tracks: gains blue, losses red, copy-neutral LOH grey,
darker for calls present in more cells. All 98 pages, best agreement first, are in the project files
(`tumor-only-benchmark/per_tumor_array_vs_clincnv.pdf`).

The best agreement (SNU-626). ABSOLUTE calls this cell line near-triploid with one genome doubling, while ClinCNV reads its
most common level as 1/1, so every ClinCNV copy number is one lower than the array's. The pattern of gains and losses is
the same.

![SNU-626](images/real_data_tumor_only_fig4_SNU-626.png)

A near-triploid cell line (SNU-213). The arms at the most common coverage level have BAF around 0.33/0.67 (2/1): this is
what the `##Triploid evidence` warning looks for. Chromosomes 15 and 16 sit lower, with BAF at 0.5: they are the 1/1
level, the real 2 copies. ClinCNV finds these two allele-balanced chromosomes and moves its baseline down to them, so
most of the genome is read as 3 copies, as on the array.

![SNU-213](images/real_data_tumor_only_fig4_SNU-213.png)

The worst agreement (G-401). The array is flat. ClinCNV calls a chr7p gain (seen in the exome coverage, so likely
gained in culture after the array was made) and many low-level subclonal gains, the noise also seen in the fibroblasts.

![G-401](images/real_data_tumor_only_fig4_G-401.png)

## Ploidy: which level is 2 copies

Without a matched normal, no tool knows for sure which coverage level of a tumor is "2 copies". A near-triploid tumor
whose most common state is 2/1 looks like a diploid tumor with many changes; a doubled tumor (2/2) looks exactly like a
diploid one.

**What "moving the baseline down" means.** ClinCNV first takes the median coverage level of the chromosome arms as 2
copies. Then it looks for arms whose BAF stays at 0.5 (allele-balanced arms). If such arms sit below the median level,
the median was on gained arms, and the balanced level is the real 2 copies: ClinCNV then takes that lower level as 2
copies, it "moves the baseline down". The header line `##Triploid evidence` says so ("baseline was moved to a lower
BAF-balanced level"). In a near-triploid tumor this is the right fix when a few arms are still 1/1. When no balanced
arm lies below the median, ClinCNV keeps the median level as 2 copies; in a near-triploid tumor 3 copies are then reported
as 2. The calls still point in the right direction relative to the rest of the genome, so the CNA results above are
not affected, but the copy numbers are too low by a third.

ClinCNV writes two header lines to catch this. `##Triploid evidence` checks whether the arms at the median level have the
1/3-2/3 allele frequencies of a 2/1 state. `##Baseline likelihoods` fits the whole genome under each reading of the
baseline (1/1, 2/1, 2/2 and, when the run moved its baseline, 2/1 at the median level) and says which needs the fewest
and simplest CNAs. When the answer is a 2/1 reading, it advises `--triploid`.

**How good is this advice?** The best ploidy truth for cell lines is the karyotype (modal chromosome number / 23,
available for 36 of our cell lines). Following the advice, ClinCNV puts 26 of 36 cell lines in the right ploidy class (default
17), more than the array-based ABSOLUTE (22), and calls no diploid cell line non-diploid. Near-tetraploid cell lines stay a weak
point: in tumor-only mode they look diploid.

![Ploidy against karyotype](images/real_data_tumor_only_ploidy_vs_karyotype.png)

*Each panel: one dot per karyotyped cell line, karyotype ploidy (x) against the tool's ploidy (y). Green squares mark
the same ploidy class (below 2.5, 2.5-3.5, above 3.5); the title counts the cell lines in them. The last panel is
ClinCNV after rerunning with `--triploid` wherever the header advised it.*

**Rerunning with `--triploid`** moves near-triploid cell lines to a ploidy of about 3. Of the 26 rerun cell lines that the other
tools agree are near-triploid, 25 get the right ploidy class (7 by default). The header advised the rerun for 23 of
these 26, and 22 of those 23 get the right class. The plot shows every rerun cell line; the faded triangles are the 8 cell lines
that were rerun for this benchmark without the header advising it (Hs 695T, TEN and NCI-H1184 among the near-triploid
ones).

![--triploid reruns](images/real_data_tumor_only_triploid_reruns.png)

*One pair of dots per rerun cell line: ClinCNV's ploidy by default (orange) and with `--triploid` (blue), against the
median ploidy of the other tools (x). Green squares mark the right ploidy class. Circles: the header advised the rerun;
faded triangles: it did not.*

**The fourth reading closes most of the remaining gap.** In 66 of the 99 tumors ClinCNV moved its baseline below
the median level. Reading the median level as 2/1 as well, the test advises `--triploid` for 18 of the 23
near-triploid cell lines among them, at the cost of one cell line that the other tools call diploid (PK-45H, ploidy 2.25-2.44, no karyotype).

**How ClinCNV finds the allele-balanced arms.** Exome BAF is noisier than a binomial model expects, and how much
noisier differs from sample to sample. ClinCNV therefore measures each tumor's own BAF noise (one overdispersion value
per sample) and then asks, per arm, whether its SNPs fit one peak at BAF 0.5 better than two mirrored peaks at
0.5 ± d. An arm counts as balanced unless two peaks fit clearly better. This keeps truly balanced arms even in noisy
exomes, such as chromosomes 15 and 16 of SNU-213, where 11-16% of the SNPs look shifted by chance.

The array answer key (ABSOLUTE) is itself a tumor-only estimate and disagrees with every other tool on several cell lines.
Details, and the cell lines where the tools disagree, are in [Ploidy in detail](#ploidy-in-detail).

---

# Technical details

## The data

| | What it is | Number |
|---|---|---|
| Tumors | CCLE cancer cell lines, Agilent exome capture, aligned BAMs (hg38) from the open DepMap/CCLE AWS bucket. Drawn at random within lineages (17 lymphoid, 11 myeloid, 9 lung, 6 each uterus, stomach/esophagus, ovary, ...), only cell lines with an array profile | 100 |
| Background | Non-cancerous fibroblast cell lines sequenced with the same kit (one cell line with array CNAs was left out) | 26 |
| Answer key | CCLE 2012 Affymetrix SNP6 array segments (cBioPortal, `cellline_ccle_broad`), lifted from hg19 to hg38. Tumor-only arrays, normalised against a pool of normal arrays | 100 tumors |
| Raw array data | SNP6 CEL files of the same arrays (GEO GSE36139), processed with crlmm into log R ratio and BAF for the per-tumor pages | 98 tumors |
| Purity, ploidy, WGD | ABSOLUTE estimates from the same SNP6 arrays (cBioPortal, `ccle_broad_2019`) | 99 tumors |

No open-access tumor-normal exome pairs with an independent answer key could be found, so we used cancer cell lines.
**The arrays are tumor-only too**: CCLE ran no matched normal for the cell lines, and the array copy numbers are relative
to a pool of unrelated normal arrays. So the answer key has the same blind spot as ClinCNV about which level is 2 copies.

ClinCNV 2.0 ran in tumor-only mode (`--onlyTumor`) on all 126 samples together, with default settings, on 153,193 exome
targets and B-allele frequencies at common SNPs (gnomAD AF >= 1%, about 240,000 sites in the targets). The exome target
list was derived from fibroblast coverage because the capture kit file is not distributed with the data. It ran three
times, with different off-target coverage:

| Setup | Off-target coverage |
|---|---|
| **On-target only** (main results) | none |
| **100 kb, masked** | 100 kb windows between targets; windows overlapping common CNV regions or segmental duplications are removed |
| 50 kb | 50 kb windows between targets (48,178 windows), nothing removed |

## How calls were compared with the arrays

Each exome target on chromosomes 1-22 gets a state from the array (gain, loss or no change, with a threshold of 0.2 in
log2 ratio) and a state from ClinCNV (copy number above, below or equal to 2). Two measures:

- **Found** (recall): array gains and losses that ClinCNV calls in the same direction. Counted per target, and per array
  CNA (a CNA counts as found when at least half of its targets are called).
- **Confirmed** (precision): ClinCNV calls whose targets lie in an array change in the same direction (at least 0.1 in
  log2 ratio, a looser threshold because array ratios are compressed).

An array only measures relative copy number: its log2 ratio 0 is the average copy level of the tumor, not 2 copies.
ClinCNV instead decides which level is 2 copies. To score the calls independently of that decision, the array profile is
shifted so that 0 is the level ClinCNV calls 2 copies. Whether that decision itself was right is checked separately (see
"Ploidy in detail"). If the array profile were simply centred on its median instead (the usual way to read an array),
loss recall would drop from 84% to 54% of targets (50 kb run): in the near-triploid cell lines where ClinCNV correctly moved
its baseline, the median-centred array would make ClinCNV look wrong.

**Two numbers for every result:**

1. **All array CNAs**: every array CNA counts, as if the arrays were perfect.
2. **Confirmed by coverage**: array CNAs that leave no trace in the exome coverage of that tumor (coverage ratio against
   the fibroblasts moves by less than 0.05 in log2, or the other way) are left out. The arrays were made around 2012,
   the exomes later, and cell lines change in culture, so some array CNAs are no longer in the sequenced cells. This
   removed 7% of array losses and 8% of array gains of 10 or more targets.

## Full results

On-target only (main setup):

| | Gains: all array CNAs | Gains: confirmed | Losses: all array CNAs | Losses: confirmed |
|---|---|---|---|---|
| Array-changed targets called in the same direction | 97% | 97% | 91% | 91% |
| Array CNAs of 10 or more targets found | 3,193/4,147 (77%) | 3,148/3,816 (82%) | 1,516/2,294 (66%) | 1,510/2,127 (71%) |
| ClinCNV calls confirmed by the array | 80% of 7,256 calls | | 78% of 2,325 calls | |
| Called targets confirmed by the array | 68% | | 77% | |

The numbers of array CNAs differ slightly between setups because the array is recentred on the level ClinCNV calls 2
copies (see [How calls were compared](#how-calls-were-compared-with-the-arrays)).

**Off-target setups** (these three runs used an earlier version of the balanced-arm test, so the on-target column
differs slightly from the table above):

| | On-target only | + 100 kb masked | + 50 kb |
|---|---|---|---|
| Array-gained targets called (all / confirmed) | 97% / 97% | 97% / 97% | 93% / 93% |
| Array-lost targets called | 92% / 92% | 92% / 92% | 84% / 84% |
| Array gains of 10+ targets found | 77% / 83% | 77% / 83% | 77% / 82% |
| Array losses of 10+ targets found | 67% / 72% | 68% / 73% | 66% / 71% |
| Gain calls confirmed | 78% of 7,393 | 78% of 7,502 | 76% of 20,248 |
| Loss calls confirmed | 81% of 2,274 | 80% of 2,356 | 69% of 7,795 |
| Calls per tumor (with array data) | 97 | 99 | 280 |
| Calls per fibroblast cell line | 98 | 97 | 186 |

Masked 100 kb windows give the same result as on-target coverage alone, with slightly more losses found. Unmasked 50 kb
windows are too noisy in exomes: each window has little coverage, and polymorphic CNV regions between targets look like
CNAs. With them a CNA is split into more calls: the median confirmed call is 2.3 Mb long instead of 5.5 Mb, and 21% of
the calls cover fewer than 10 targets (1% on-target). So the number of confirmed calls almost triples (74 to 204 per
tumor) while the array CNAs found stay the same (47 per tumor), and fewer array-changed targets are called (93% and 84%
instead of 97% and 91%).

**By size** (on-target only; the summary figure, panel a):

| Array CNA size (exome targets) | Gains found: all | Gains found: confirmed | Losses found: all | Losses found: confirmed |
|---|---|---|---|---|
| 1-9 | 24% | 28% | 7% | 9% |
| 10-30 | 38% | 45% | 31% | 36% |
| 31-100 | 59% | 69% | 63% | 70% |
| 101-300 | 88% | 89% | 82% | 85% |
| more than 300 | 98% | 98% | 90% | 91% |

CNAs of fewer than 10 targets are below ClinCNV's default minimum length for somatic calls (`--lengthS 9`) and are often
single array probes in regions with few exome targets, so they are expected to be missed.

**By cell fraction of the call** (on-target only; panel b):

| Call cell fraction | Gains confirmed | Losses confirmed |
|---|---|---|
| up to 0.2 | 25% of 1,231 | 26% of 186 |
| 0.2-0.3 | 65% of 1,076 | 50% of 151 |
| 0.3-0.5 | 94% of 1,051 | 75% of 517 |
| 0.5-0.8 | 97% of 1,745 | 82% of 519 |
| 0.8-1.0 | 98% of 2,153 | 93% of 909 |

Keeping only calls with a cell fraction of 0.3 or more leaves 71 calls per tumor (instead of 96), of which 96% of gains
and 85% of losses are confirmed.

### Low-level calls, seen in the fibroblasts

The 26 fibroblast cell lines have flat array profiles. With on-target coverage only, ClinCNV still makes 88 autosomal calls per
fibroblast cell line (186 with 50 kb off-target windows). Most of them are not errors:

- **About 34 per line are small copy-neutral LOH calls** (median 0.3-0.5 Mb) at a cell fraction of 0.3 or more. In a
  normal genome these are germline runs of homozygosity. ClinCNV calls them correctly, but without a matched normal it
  can not tell them from somatic LOH.
- **About 8 per line are small gains and losses at loci that come back in other fibroblast lines** (for example chr17 at
  41 Mb in 14 of 26 lines, chr1 at 120 Mb, the HLA region, chr19 at 43 Mb, chr7 at 142 Mb, chr8 at 12 Mb). These are
  common germline CNVs, mostly in segmental duplications. The same loci explain about 3 calls per tumor (purple in
  panel c); 2 of them overlap an array CNA as well.
- **About 2 per line are other small gains and losses** at a cell fraction of 0.3 or more: private germline CNVs or noise.
- **About 37 per line are low-level gains and losses** (cell fraction below 0.3) covering whole arms, median 21 Mb.

All calls at 0.3 or more cover 1.2% of the genome per line (1.6% with 50 kb windows). The masked 100 kb run gave about the
same as on-target only. Female cell lines also get
subclonal chrX losses, which may be real (loss of one X is common in cultured cells). In the tumors, calls of this kind
are the low-level calls that the arrays don't confirm. A change of 15-20% of cells is also below what the arrays can show,
so some of them may be real, but the fibroblasts suggest most are noise from batch differences between samples.

## Ploidy in detail

### Against ABSOLUTE

ClinCNV's ploidy (from its clonal calls, cell fraction >= 0.8, default run) is within 0.5 of ABSOLUTE's for:

| ABSOLUTE ploidy | cell Lines | ClinCNV ploidy within 0.5 |
|---|---|---|
| below 2.5 (near-diploid) | 56 | 95% |
| 2.5-3.5 (near-triploid) | 31 | 35% |
| above 3.5 (near-tetraploid) | 12 | 0% |

In near-triploid cell lines, ClinCNV moves its baseline down to the true 2-copy level when it finds allele-balanced arms below
the median level; in the others it keeps the median level, so 3 copies are reported as 2. Near-tetraploid cell lines look like
diploid cell lines in coverage and allele frequencies; only `--WGD` can tell ClinCNV that a tumor is doubled.

### The triploid warning

When most arms at the median coverage level are allele-imbalanced with |BAF - 0.5| of 0.13-0.21 (the 1/3 vs 2/3 of a 2/1
state at high purity), the `##Triploid evidence` header line says "a triploid (2/1) baseline is suspected, try to rerun
with --triploid flag!". The rerun with `--triploid` then takes the median level as 2/1. In the 99 tumors with ABSOLUTE
ploidy:

| ABSOLUTE ploidy | cell Lines | Warning fired | Baseline moved down to balanced arms (see "What moving the baseline down means") |
|---|---|---|---|
| near-diploid | 56 | 2 (4%) | 41 |
| near-triploid | 31 | 9 (29%) | 21 |
| near-tetraploid | 12 | 5 | 4 |

So the warning is rarely wrong for diploid cell lines, and in near-triploid cell lines it mostly fires where ClinCNV could not fix
the baseline itself. Rerun with `--triploid`, SF-295 went from ploidy 2.01 to 2.99 (ABSOLUTE: 3.13). The two
near-diploid cell lines where the warning fired (MCAS, NB-4) are not diploid by any other measure (see below).

### The baseline test against ABSOLUTE

The `##Baseline likelihoods` header line compares readings of the run's baseline level (1/1, 2/1, 2/2) after calling. Each
reading's segments get their best allele-specific state and the totals are compared, using coverage, BAF and ClinCNV's
priors (how it works and its results on 26 simulated tumors:
[Working with non-diploid tumors](../nondiploid_tumors/README.md)). All 126 samples were rerun with the final code
(on-target only). Without a matched normal there are no somatic SNVs, and then a 2/2 genome looks exactly like a 1/1
genome (see the WGD section of the [somatic manual](../somatic_CNA_analysis.md#whole-genome-duplication)). The cell line
therefore only advises a rerun for 2/1 (`--triploid`), never between 1/1 and 2/2.

Best reading, by ABSOLUTE's ploidy class:

| ABSOLUTE ploidy | cell Lines | Test says 1/1 | 2/1 | 2/1 at median | 2/2 |
|---|---|---|---|---|---|
| near-diploid | 56 | 27 | 9 | 3 | 17 |
| near-triploid | 31 | 6 | **8** | **15** | 2 |
| near-tetraploid | 12 | 4 | 5 | 0 | 3 |

So the test picks a 2/1 reading for 23 of 31 near-triploid cell lines. Most of its 2/1 picks in "near-diploid" cell lines are
cell lines that ABSOLUTE alone calls diploid (see the next section).

**Why it picks 2/1 in cell lines that ABSOLUTE does not call near-triploid.** It is not low clonality: in both groups only 5-7% of the called genome is clonal.
In the exome, the "false" 2/1 cell lines look almost like the true ones. At the run's baseline level, 83% of the arms are
allele-imbalanced (|BAF - 0.5| around 0.17, the 1/3-2/3 of a 2/1 state) against 98% in the true 2/1 cell lines. The remaining
balanced arms sit at the same coverage. Malme-3M shows what the model does with such a genome (per-segment fits from the
model's own input):

- 9 large segments at the baseline coverage have a BAF of 0.65-0.68, 3 have 0.56-0.58, and 8 are copy-neutral LOH.
- **Read as 1/1**, every imbalanced segment needs its own event: a 2/0 subclone at 35% of the cells. Each pays the event
  prior (`--scoreS`, 100), so 9 x 100.
- **Read as 2/1**, the imbalanced segments are the baseline and cost nothing; only the 3 balanced ones need an event
  (a subclonal 2/2).
- The LOH segments cost one event in both readings (2/0 or 3/0). The data fit both readings about equally well, so the
  priors decide, and 2/1 wins by 1,555.

**A stronger balanced-arm penalty was tried and dropped.** Penalising balanced states under a 2/1 reading changed
nothing: the model then explains the balanced segments with nearly balanced states (3/2, or 2/2 at a slightly different
coverage). The balanced segments only fit BAF 0.5 a little better than 0.6 (about 40 in -2 log-likelihood for a whole
arm), because exome BAF is noisy. A per-arm penalty would have to be about 500 per balanced arm to remove the "false"
calls. It would also cost true 2/1 calls (SF-295 has 2 balanced segments at its baseline level). And it would only help
if ABSOLUTE were right about these cell lines, which it mostly is not.

### Other answer keys: two more copy-number tools and karyotypes

The CCLE arrays have no matched normal (cell lines rarely have one), so ABSOLUTE's ploidy is itself a tumor-only estimate.
We collected every other ploidy measurement we could find for the same cell lines:

| Answer key | What it is | cell Lines |
|---|---|---|
| ABSOLUTE | CCLE SNP6 arrays (the answer key above) | 99 |
| PICNIC | Sanger's own SNP6 arrays of the same cell lines (Cell Model Passports) | 45 |
| PureCN, Sanger WES | Sanger's exomes of the same cell lines (Cell Model Passports) | 44 |
| PureCN, Broad WES | Broad exomes, probably the same data we used (Cell Model Passports) | 95 |
| **Karyotype** | modal chromosome number from cytogenetics: DSMZ catalogue (33 cell lines) and the NCI-60 SKY archive at NCBI (3 cell lines); ploidy = modal number / 23 | 36 |

The tools disagree a lot: ABSOLUTE and PICNIC put a cell line in the same ploidy class (below 2.5, 2.5-3.5, above 3.5) for only
28 of 48 cell lines, and the correlation of the ploidies between any two tools is 0.4-0.75.

**Against the karyotype** (36 cell lines: 16 diploid, 12 triploid, 8 tetraploid by modal number; the figure in
[Ploidy](#ploidy-which-level-is-2-copies)), ploidy class agreement:

| Tool | cell Lines | Same class as karyotype | Diploid | Triploid | Tetraploid | Diploid cell line called non-diploid |
|---|---|---|---|---|---|---|
| ABSOLUTE | 36 | 61% | 15/16 | 6/12 | 1/8 | 1 |
| PICNIC (Sanger SNP6) | 25 | 72% | 10/11 | 5/8 | 3/6 | 1 |
| PureCN (Sanger WES) | 24 | 58% | 10/11 | 2/8 | 2/5 | 1 |
| PureCN (Broad WES) | 33 | 73% | 14/15 | 7/10 | 3/8 | 1 |
| ClinCNV, default | 36 | 47% | 16/16 | 1/12 | 0/8 | 0 |
| **ClinCNV, following the advice** | 36 | **72%** | 16/16 | **10/12** | 0/8 | 0 |

"Following the advice" means: rerun with `--triploid` when `##Baseline likelihoods` picks a 2/1 reading, else keep
the default run.

- **All 14 karyotyped cell lines where the test picks a 2/1 reading are non-diploid by karyotype** (10 triploid, 4
  tetraploid), including MOLM-16 (85 chromosomes), NB-4 (78), SIG-M5 (78), LP-1 (79), RPMI-8402 (90) and Malme-3M
  (82), which ABSOLUTE calls 1.6-2.0.
- In the 8 karyotypically tetraploid cell lines the test picks 2/1 4 times, 2/2 3 times and 1/1 once, and it also picks 2/2
  in 5 of the 16 diploid cell lines, so 2/2 can't be used without somatic SNVs.

**Against the consensus of the other tools** (79 cell lines where most of ABSOLUTE, PICNIC and the two PureCN runs agree):
ClinCNV by default gets 38/38 diploid, 7/27 triploid and 0/14 tetraploid cell lines right; following the advice **37/38,
22/27** and 0/14 (the one diploid miss is PK-45H).

The cell lines where the test picks a 2/1 reading although ABSOLUTE does not call them near-triploid, by the other tools:

| cell Line | ABSOLUTE | PICNIC | PureCN Sanger | PureCN Broad | Karyotype (modal / 23) | Test picks |
|---|---|---|---|---|---|---|
| KNS-60 | 1.20 | | | 3.97 | | 2/1 |
| HCC1395 | 1.48 | 2.70 | 3.07 | 2.88 | | 2/1 at median |
| NB-4 | 1.62 | 3.38 | 3.51 | 3.16 | 3.4 (78, DSMZ) | 2/1 |
| JHOS-4 | 1.67 | 3.92 | 3.28 | 3.24 | | 2/1 at median |
| MOLM-16 | 1.83 | 3.50 | 3.29 | 3.33 | 3.7 (85, DSMZ) | 2/1 |
| LP-1 | 1.92 | 3.55 | 3.59 | 3.65 | 3.4 (79, DSMZ) | 2/1 |
| MCAS | 1.94 | | | 3.36 | | 2/1 |
| Malme-3M | 1.95 | | | 3.40 | 3.6 (82, NCI-60 SKY) | 2/1 |
| RPMI-8402 | 1.95 | 3.78 | 3.56 | 1.85 | 3.9 (90, DSMZ) | 2/1 |
| NCI-H1341 | 2.04 | 3.67 | 3.72 | 3.70 | | 2/1 |
| TC-71 | 2.05 | 3.68 | 3.72 | | 3.3 (75, DSMZ) | 2/1 |
| PK-45H | 2.25 | | | 2.44 | | 2/1 at median |
| SIG-M5 | 3.55 | 3.37 | 3.54 | 3.33 | 3.4 (78, DSMZ) | 2/1 |
| GSU | 3.72 | | | 3.62 | | 2/1 |
| SNU-1077 | 3.90 | | | 3.77 | | 2/1 |
| COV318 | 3.96 | | | 3.91 | | 2/1 |
| SH-10-TC | 4.75 | | | 3.86 | | 2/1 |

In 11 of the 12 cell lines that ABSOLUTE calls diploid, the karyotype or most other tools say polyploid; the exception is
PK-45H (ABSOLUTE 2.25, PureCN 2.44, no karyotype), most likely a false pick. In the 5 cell lines that ABSOLUTE calls
tetraploid, a 2/1 reading is still the right direction: non-diploid, and closer than 1/1.

### Pages with every tool

For the 25 cell lines where the test and ABSOLUTE disagree about 2/1, one page per cell line shows the
array with its copy numbers read at ABSOLUTE's and at PICNIC's ploidy, both PureCN profiles, the exome, and ClinCNV by
default and with `--triploid`. The title line lists every tool's ploidy and the karyotype. All pages are in the project
files (`tumor-only-benchmark/disputed_ploidy_all_tools.pdf`).

MOLM-16: ABSOLUTE reads it as diploid (1/1) with LOH (1/0) of chromosomes 4 and 5. PICNIC, both PureCN runs and ClinCNV
with `--triploid` read the same array and exome as mostly 2/1, with 2/0 on chromosomes 4 and 5, which fits the karyotype
(85 chromosomes).

![MOLM-16 with every tool](images/real_data_tumor_only_tools_MOLM-16.png)

Malme-3M: near-tetraploid by karyotype (82 chromosomes). ABSOLUTE reads it as diploid, PureCN as 3.4.

![Malme-3M with every tool](images/real_data_tumor_only_tools_Malme-3M.png)

### Rerunning with `--triploid`

Each of the 37 cell lines that are near-triploid by ABSOLUTE, or that got the triploid warning, was rerun alone with
`--triploid`, and so was every cell line that a later version of the test advised (48 cell lines in all). The table is at the end
of the next section.

### The fourth reading: 2/1 at the median level

When ClinCNV moves its baseline down to a lower allele-balanced level, that level is a real 2-copy level, so 1/1 is the
right reading of it; but in a near-triploid tumor the run's ploidy then stays at 2.2-2.6 instead of about 3, and the
three readings of the moved level never advise `--triploid`. The fourth reading, "2/1 at median", reads the median
coverage level as 2/1, as `--triploid` does. It is added only when the run moved its baseline (by more than 1% of the
coverage), and changes no other output (20 of 20 simulated output files identical apart from the header line).

66 tumors have a moved baseline. Best reading against the consensus of the other tools (else
ABSOLUTE's class) and against the karyotype:

| Moved-baseline cell lines | cell Lines | 1/1 | 2/1 | 2/1 at median | 2/2 |
|---|---|---|---|---|---|
| near-diploid | 37 | 21 | 3 | 2 | 11 |
| near-triploid | 23 | 3 | 2 | **16** | 2 |
| near-tetraploid | 6 | 2 | 2 | 0 | 2 |
| karyotype diploid | 14 | 11 | 0 | 0 | 3 |
| karyotype triploid | 7 | 0 | 3 | 3 | 1 |
| karyotype tetraploid | 6 | 1 | 3 | 0 | 2 |

Of the five "near-diploid" 2/1 picks, only PK-45H is diploid by consensus. Malme-3M and RPMI-8402 are polyploid by
karyotype, and KNS-60 and JHOS-4 are diploid only by ABSOLUTE (PureCN 3.2-4.0). The near-tetraploid ones (TC-71 and LP-1,
3.3 and 3.4 by karyotype) get a ploidy of about 3 with `--triploid`, closer than 2.

Against all 48 cell lines with `--triploid` reruns:

| | Default run right | `--triploid` right |
|---|---|---|
| Consensus triploid (26 cell lines) | 7 | **25** |
| Consensus diploid (2 cell lines: A-204, PK-45H) | 2 | 0 |
| Consensus tetraploid (7 cell lines) | 0 | 0 (reads them as about 3) |
| Karyotype triploid (10 cell lines) | 1 | **10** |
| Karyotype diploid or tetraploid (6 cell lines) | 2 | 0 |

## Whole genome doubling hint

The `##WGD evidence` header line (first line in [panel e](#what-to-expect)) reports the Bielski criterion:
major copy number >= 2 on more than half of the autosomes, counted from clonal calls only (cell fraction >= 0.8). It
also reports the LOH fraction and the ploidy. ABSOLUTE found at least one genome doubling in 50 of the 99 cell lines.
How often the criterion was met:

| Cell lines | Criterion met |
|---|---|
| Doubled according to ABSOLUTE (50) | 10 (20%) |
| Not doubled according to ABSOLUTE (49) | 2 (4%) |

So when the criterion is met it is usually right, but it is seldom met, because a doubled tumor in tumor-only mode is
usually read as diploid.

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
and some tumors need more than 14 GB at their peak, so the run restarted itself about 10 times. Each restart skips the
samples already called.

## Files

Coverage tables, BAF files, target lists, the array answer key and the per-tumor pages are in the project files under
`tumor-only-benchmark/`. Scripts: `helper_scripts/real_data/ccle_tumor_only.py` (sample selection, target list, download
and extraction, answer key), `score_tumor_only.py` (scoring), `tumor_only_report.py` (purity, ploidy, WGD, genome plots
and the per-tumor pages, `fig4`), `tumor_only_summary_figs.py` (the summary figures). Per-cell line ploidies of every tool,
the karyotype, ClinCNV's default and `--triploid` ploidy and the baseline test's pick are in
`tumor-only-benchmark/final/final6_ploidy.tsv`.
