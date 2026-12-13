# ClinCNV on real data: germline CNVs in 1000 Genomes exomes and genomes

This report answers one question: **if a patient carries a rare deletion or duplication, how often does ClinCNV find it?**
"Rare" means the variant is carried by fewer than 1 in 100 people. Most disease-causing CNVs fall into that group.

We tested ClinCNV on publicly available data from healthy people of the 1000 Genomes Project. For the answer key we used
long-read sequencing of the same people: long reads see deletions and duplications directly, so they show which CNVs each
person really carries.

## In short

- **Genomes (WGS): ClinCNV finds 98% of rare deletions** that are visible in the sequencing coverage (87% if every long-read
  call is taken as true), **and 89% of rare duplications** (78%). Deletions of two or more 1 kb windows are found 98-100% of the time.
- **Exomes (WES): ClinCNV finds 74% of rare deletions** (59%) **and 61% of rare duplications** (46%). Deletions covering two
  or more exome targets are found 84-91% of the time.
- The hardest case is a CNV that covers **a single exome target**: about 60% of those are found. A single target is a
  very small piece of DNA (often about 120-200 base pairs), so the signal is weak.
- Each person gets **10-20 rare calls** (exome: about 10 deletions and 9 duplications; genome, chromosomes 1-5: about 18
  deletions and 13 duplications). About **half of the rare genome calls are confirmed** by long reads, and many of the rest
  fall in regions where long-read callsets themselves are known to be incomplete. Calls should be reviewed before reporting,
  as for any CNV caller.
- A **minimum call score** trades sensitivity for precision. In genomes, a score of 40 still finds 92% of rare deletions
  with a third fewer calls.
- **chrX works as well as the other chromosomes**, in men and in women. ClinCNV recognised the sex of all 199 people.

## The data

| Cohort | What it is | Samples | Answer key |
|---|---|---|---|
| **Exome** | 1000 Genomes exomes from one sequencing centre (Broad Institute, Agilent SureSelect capture, data from 2012-2013), median depth 78x (31-301x) | 332 | long reads for 327 of them |
| **Genome** | 1000 Genomes 30x genomes (sequenced around 2019), chromosomes 1-5 and X (chrY used only to recognise sex), coverage in 1,000 base pair windows | 199 (103 women, 96 men) | long reads for 182 of them |

Long-read answer keys: the Oxford Nanopore long-read study of the 1000 Genomes Project (1KG_ONT_VIENNA, about 1,000 people) and
the HGSVC3 assemblies (65 people). How common a variant is in the population was taken from the ONT study.

All data are open access. Calling used ClinCNV 2.0 in cohort mode with `--lengthG 0` (calls of any length allowed; see
"Settings" below).

## Two numbers for every result

Every result is given twice:

1. **All long-read events**: every long-read deletion or duplication counts, as if the answer key were perfect.
2. **Confirmed by coverage\***: long-read events that leave no trace at all in the short-read coverage of that person (no
   drop for a deletion, no rise for a duplication) are left out. Such events are most likely errors in the answer key, such as wrong
   genotypes or coordinates that don't match between genome builds. No CNV caller that reads coverage could find them.

The true performance lies between the two numbers, probably closer to the second. For rare deletions in genomes, 12% of the
long-read events showed no coverage change (5% in the HGSVC3 assemblies, which are of higher quality).

## Rare deletions\*\*

![Rare deletions found by ClinCNV, by size](images/real_data_germline_rare_deletions_by_size.png)

Size is counted in exome targets (exome) or in 1 kb windows (genome). Which long-read events were tested is explained in
the footnote \*\* at the end.

| Rare deletions found | Exome: all events | Exome: confirmed\* | Genome: all events | Genome: confirmed\* |
|---|---|---|---|---|
| ONT answer key | 301/507 (59%) | 300/403 (74%) | 2,124/2,444 (87%) | 2,105/2,152 (98%) |
| HGSVC3 answer key | 21/37 (57%) | 21/35 (60%) | 726/845 (86%) | 720/799 (90%) |

## Rare duplications\*\*

![Rare duplications found by ClinCNV, by size](images/real_data_germline_rare_duplications_by_size.png)

| Rare duplications found (ONT answer key) | All events | Confirmed by coverage\* |
|---|---|---|
| Exome | 231/507 (46%) | 230/376 (61%) |
| Genome | 304/391 (78%) | 276/310 (89%) |

Long-read studies record many duplications as insertions, so the duplication answer key is smaller and less certain than the
deletion key. It combines duplications called directly (Sniffles2) with inserted sequence that copies the neighbouring DNA.

## How many calls per person, and how many are real

ClinCNV reports every CNV it sees, common or rare. Most calls are common CNVs that many healthy people carry; a diagnostic
filter on population frequency removes them. The numbers that matter for review are the **rare calls**: CNVs that ClinCNV
sees in only one person of the cohort.

| Per person (median) | Exome (all chromosomes) | Genome (chromosomes 1-5 only) |
|---|---|---|
| All deletion calls | 77 | 463 |
| All duplication calls | 26 | 204 |
| Rare deletion calls | 10.5 | 18 |
| Rare duplication calls | 9 | 13 |

The genome numbers count calls on chromosomes 1-5 only; chrX is counted separately in the chrX section. Chromosomes 1-5 are
about a third of the genome, so a whole genome would give roughly three times these numbers. The exome numbers cover all
chromosomes, including X and Y.

**How many calls are real** is measured in the people who have the most complete answer key (the HGSVC3 assemblies; 10 of the
exomes and 33 of the genomes):

| Deletion calls confirmed by long reads | Exome | Genome, chr1-5 |
|---|---|---|
| All deletion calls | 29% (848 calls) | 33% (18,320 calls) |
| Rare deletion calls | 19% (105 calls) | 52% (858 calls) |

These are lower limits. The long-read answer keys are not complete: they miss part of the real CNVs, especially in
repetitive and highly variable regions (for example KIR, GSTM1 and CFHR1/3). Many of ClinCNV's unconfirmed calls sit
exactly in these regions, and those common CNVs are rarely relevant for diagnostics. Duplication precision can't be measured
fairly yet, because the duplication answer key is far from complete.

### Choosing a minimum call score

Every ClinCNV call has a score (the log-likelihood column of the output). Raising the minimum score removes weak calls:
fewer calls to review and a larger share of real ones, at the cost of missing some real CNVs.

![Precision and sensitivity at different minimum call scores](images/real_data_germline_score_threshold_precision_recall.png)

| Minimum score | Exome: rare deletions found | Exome: calls confirmed | Exome: rare deletion calls per person | Genome: rare deletions found | Genome: calls confirmed | Genome: rare deletion calls per person |
|---|---|---|---|---|---|---|
| all calls | 74% | 29% | 10.5 | 98% | 33% | 18 |
| 30 | 65% | 34% | 6 | 96% | 35% | 15 |
| 40 | 56% | 39% | 4 | 92% | 36% | 13 |
| 60 | 43% | 49% | 3 | 81% | 42% | 10 |
| 80 | 33% | 53% | 2 | 67% | 46% | 8 |
| 100 | 23% | 55% | 2 | 56% | 49% | 7 |
| 150 | 10% | 56% | 1 | 37% | 56% | 5 |

"Rare deletions found" uses the answer key confirmed by coverage\*. In genomes the score can be raised to about 40 with little
loss of sensitivity. In exomes every step up costs sensitivity, so for diagnostics we recommend keeping all calls and
filtering by frequency and gene content instead. Precision rises only to about 55%, because most remaining unconfirmed calls
are common CNVs in regions where the answer key itself is incomplete.

## chrX: men and women

ClinCNV recognises each person's sex from chrX and chrY coverage. It did so correctly for all 199 people (checked
independently from coverage); this needs chrY windows in the input even when chrY isn't analysed. The pseudoautosomal regions
are given with `--par` (GRCh38: `chrX:10001-2781479;chrX:155701383-156030895`).

The long-read answer key has very few rare chrX events (four rare deletions), so for chrX we compare **all** long-read events,
common and rare, with the same measure on chromosomes 1-5:

| Found by ClinCNV (confirmed by coverage\*), all frequencies | chr1-5 | chrX, men | chrX, women |
|---|---|---|---|
| Deletions | 54% (20,246/37,736) | 63% (278/442) | 49% (232/470) |
| Duplications | 69% (753/1,096) | 84% (37/44) | 71% (40/56) |
| Calls per person on chrX outside the pseudoautosomal regions (deletions / duplications) | | 63 / 19 | 53 / 14 |

chrX behaves like the other chromosomes. Men do a bit better, because a deletion in a man removes the only copy and the
coverage drops to zero. Common CNVs are found less often than rare ones on every chromosome (54% against 98% for deletions):
ClinCNV compares each person with the rest of the cohort, and a CNV carried by many people shifts that reference.

Two women were left out of the chrX numbers because their cell lines have lost part of an X chromosome: HG00732 (chrX coverage
at 79% of other women, a mixture of cells; ClinCNV reports about 1,000 small chrX deletions) and NA20530 (54%, one X almost
entirely lost). Loss of an X during long culture is known for lymphoblastoid cell lines and would not occur in blood DNA.

## Where ClinCNV is weaker, and why

- **CNVs covering a single exome target.** One target is usually only 120-200 base pairs, so even a perfect deletion changes
  the coverage of just a handful of reads. ClinCNV finds about 60% of them. Splitting targets into overlapping
  120 bp tiles ([segmentation_before_CNV_calling](https://github.com/GermanDemidov/segmentation_before_CNV_calling))
  doesn't add sensitivity here, but it does produce more calls.
- **Older exome data.** The exome data date from 2012-2013. Capture kits and sequencers have since become more
  uniform, so current clinical exomes should do at least as well.
- **Large duplications in exomes.** Of the rare duplications covering six or more targets, 63% are found in exomes and 99% in
  genomes. We haven't yet checked why exomes miss the rest.
- **Precision.** About half of the rare genome calls are confirmed. That is typical for read-depth CNV calling and the reason
  why CNV calls are confirmed by an independent method before a clinical report.

## Settings

All numbers above use `--lengthG 0`, which lets ClinCNV report CNVs of any length, down to a single target or window.
ClinCNV's default (`--lengthG 2`) only reports CNVs that span at least three targets or windows. It gives fewer, more certain
calls, but misses almost all single-target exome CNVs. For rare-disease diagnostics we recommend `--lengthG 0`. Other settings
used: `--minimumNumOfElemsInCluster 20` (groups samples into batches of similar coverage), plus `--hg38` for the genomes.
Denoising (`--denoise 1`) gave no gain on these exomes: it found a few more deletions only by making more calls.

## Raw computational requirements

These are approximations from our runs, not a systematic measurement. "Sequential" means one thread (`--numberOfThreads 1`).
More threads shorten the wall time but need more memory.

Machines used:
- **Exomes:** cloud machine, Intel Xeon 2.1 GHz, 4 cores, 15 GB RAM.
- **Genomes:** German's PC, AMD Ryzen 5 3600 (6 cores), 32 GB RAM, Windows 10, R 4.4.3.

| Run | Sequential time | Peak memory |
|---|---|---|
| 332 exomes, 179,000 targets (measured) | 21 min | 3.6 GB |
| 200 exomes (estimate) | about 15 min | about 3 GB |
| 199 genomes, chr1-3, 669,000 windows of 1 kb (measured) | 2.3 h | 10 GB |
| 199 genomes, chr1-4, 859,000 windows (measured) | 3.3 h | 14 GB |
| 199 genomes, chr1-5 + X + Y, 1,216,000 windows (measured) | 5.2 h | 17.6 GB |
| 200 genomes, whole genome, about 2.9 million windows (rough estimate) | 11-13 h | 35-45 GB |

Memory grows roughly in proportion to the number of windows. A whole-genome cohort of 200 at 1 kb resolution therefore needs a
large-memory machine, or can be called in groups of chromosomes (as done here) on a 32 GB computer.

## \* How "confirmed by coverage" is decided

Only events with practically no coverage change are left out; weak or partial signals stay in the answer key as events
ClinCNV should find. For each long-read event we convert that person's coverage to a copy number (2 = normal):

- **Exomes:** ClinCNV's normalised copy number per target; the lowest value over the targets inside a deletion (highest
  for a duplication), so one clearly changed target is enough to keep the event.
- **Genomes:** coverage divided by the person's autosomal median and by the median of that 1 kb window across all people;
  the median over the windows inside the event.

An event is left out only if a one-copy deletion still measures **1.7 or more** (less than 30% of the expected drop to 1),
a two-copy deletion **1.4 or more**, or a duplication **2.3 or less** (less than 30% of the expected rise to 3). On chrX
outside the pseudoautosomal regions, men have one normal copy and the same rule applies relative to 1 (0.7 and 1.3).
These cutoffs were fixed before scoring and not tuned to ClinCNV. Code: `flag_truth_exome.py`, `flag_truth_wgs.py`.

## \*\* Which deletions and duplications were tested

A long-read event is tested only if coverage can measure it at all:

- **Exomes:** the event must fully cover at least one exome target (179,000 targets, the capture regions with enough
  coverage). An event that only partly overlaps a target, or lies between targets, is not tested. The smallest tested rare
  deletion is 290 base pairs long.
- **Genomes:** the event must fully cover at least one whole 1 kb window of the fixed genome grid (windows start every 1,000
  base pairs; windows that are mostly unreadable sequence, more than 30% N, are left out). So every tested event is at least
  1 kb long, but not every event longer than 1 kb is tested: an event of 1.0-2.0 kb that doesn't cover a whole window is left
  out. The smallest tested rare deletion is 1,029 base pairs long.
- The same rule applies to deletions and duplications, and to all chromosomes. Duplications come from Sniffles2 duplication
  calls plus inserted sequence of at least 100 base pairs that copies the neighbouring DNA.
- "Rare" means a population frequency below 1% in the long-read study.
- **What if every rare event of 1 kb or longer were tested?** In genomes, 580 rare ONT deletions and 90 rare duplications
  are 1-2 kb long but don't cover any whole 1 kb window: they lie across a window border, so they fill only part of two
  windows. Each window then loses only part of its coverage (a one-copy deletion that fills half of a window lowers it by a
  quarter instead of a half), so whether such an event is called is largely a matter of chance, not of the caller. ClinCNV
  still finds 58% of these deletions (337/580) and 19% of these duplications (17/90). Adding them to the tested events
  changes rare deletions found from 87% to 81% (2,461/3,024) and rare duplications from 78% to 67% (321/481), counting all
  long-read events (HGSVC3 deletions: from 86% to 81%, 820/1,018). These events can't be checked against coverage, so there
  is no "confirmed" number for them. Smaller windows (for example 500 bp) would make more of them testable, at the cost of
  noisier coverage.
- A ClinCNV call counts as finding the event if it is a call of the same kind (loss or gain) in the same person that
  overlaps the event by at least one base pair; breakpoints don't have to match.
- **Small exome events inside a target.** These are rare long-read events that overlap a target but don't cover any
  whole target, for example a 300 bp deletion in a 1 kb exon. They are not part of the main exome numbers. Here we test
  them, and compare normal target-level calling with tiling
  ([segmentation_before_CNV_calling](https://github.com/GermanDemidov/segmentation_before_CNV_calling): targets split
  into overlapping 120 bp tiles), on the same 200 exomes (all long-read events, no coverage check):

  | Rare events inside a target | Targets (`--lengthG 0`) | Tiles (`--lengthG 1`) |
  |---|---|---|
  | ONT deletions covering at least one whole 120 bp tile | 15/88 (17%) | 39/88 (44%) |
  | ONT deletions smaller than a tile's worth of the target | 6/236 (3%) | 11/236 (5%) |
  | HGSVC3 deletions covering at least one whole tile | 3/8 | 6/8 |
  | Duplications covering at least one whole tile | 4/81 (5%) | 16/81 (20%) |
  | Duplications smaller than that | 0/171 | 1/171 |

  So tiling does help exactly here: for an event that covers a whole tile but not a whole target, tiling finds two and a
  half times as many deletions and four times as many duplications. Events that don't cover even one tile stay out of reach
  for any coverage-based method. The price is more calls: per exome, 114 deletion and 69 duplication calls with tiles against
  76 and 27 with targets; deletion calls confirmed by long reads drop from 31% to 24%, and for rare calls from 27% to 11%.
  For whole-target events tiles add nothing (rare deletions found 69% against 72%, confirmed by coverage). With all 332
  exomes, target-level calling finds 20% (29/148) of the intra-target deletions that cover a whole tile. Tiling is
  therefore worth it where small intra-exon deletions matter most, if the extra calls can be reviewed.

## How to reproduce

Coverage, answer keys and scoring: `helper_scripts/real_data/` (`kg_exome_coverage.py`, `kg_wgs_coverage.sh`,
`build_truth.py`, `build_dup_truth.py`, `flag_truth_exome.py`, `flag_truth_wgs.py`, `score_germline.py`,
`threshold_sweep.py`, `score_chrx.py`). Figures: `helper_scripts/real_data/germline_report_figures.py`.
