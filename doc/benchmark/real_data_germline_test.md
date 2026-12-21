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
- **A larger exome cohort helps a little:** calling all 814 Broad exomes together finds 78% of rare deletions (63%) and
  63% of rare duplications (48%), at the same precision.
- The hardest case is a CNV that covers **a single exome target**: about 60% of those are found. A single target is a
  very small piece of DNA (often about 120-200 base pairs), so the signal is weak.
- Each person gets **10-20 rare calls** (exome: about 10 deletions and 9 duplications; genome, chromosomes 1-5: about 18
  deletions and 13 duplications). About **half of the rare genome calls are confirmed** by long reads, and many of the rest
  fall in regions where long-read callsets themselves are known to be incomplete. Calls should be reviewed before reporting,
  as for any CNV caller.
- A **minimum call score** trades sensitivity for precision. In genomes, a score of 40 still finds 92% of rare deletions
  with a third fewer calls.
- **Secondary check against the 1000 Genomes short-read SV callset** (genomes): ClinCNV finds 86% of its rare deletions and
  88% of its rare duplications (91% and 91% for events visible in the coverage). See the section at the end.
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

## How precise are the breakpoints

Measured on the rare events that ClinCNV found (the same events as in the sensitivity results above). When one CNV is split
into several calls, the outermost call ends are used. In the plots, minus means the call stops inside the event (too short)
and plus means it reaches beyond it (too long).

**Exomes.** There is no coverage between targets, so a breakpoint can only be placed at a target. The expected breakpoints
are therefore the first and the last target lying fully inside the long-read event, and the error is counted in targets.
87% of deletion breakpoints and 82% of duplication breakpoints sit exactly on the expected target; 96% and 91% are within
one target. When deletion calls are off, they are mostly one target too long. When duplication calls are off, they are mostly
too short (14% of duplication breakpoints), usually because a large duplication was found only in part.

![Exome breakpoint error in targets](images/real_data_germline_breakpoints_exome.png)

**Genomes, events up to 5 kb: distance in base pairs.** Coverage is counted in 1 kb windows, so a call can only start or
end at a window border, and even a perfect call can be up to 1 kb off. The median error is 260 bp for deletions and 370 bp for
duplications; 96% of deletion and 93% of duplication breakpoints are within 1 kb of the long-read breakpoint.

![Genome breakpoint error for events up to 5 kb](images/real_data_germline_breakpoints_genome_up_to_5kb.png)

**Genomes, events above 5 kb: error as a share of the event length.** The median error is 3.2% of the event length for
deletions and 2.2% for duplications; 91% of deletion and 78% of duplication breakpoints are within 10%. In base pairs these
breakpoints are as close as those of the short events (median 260 and 370 bp), so the window size, not the event size, sets
the precision. Large duplications are more often split into several calls (12% of their breakpoints) or found only in part,
which gives the tail beyond 25%.

![Genome breakpoint error for events above 5 kb](images/real_data_germline_breakpoints_genome_above_5kb.png)

## What separates real calls from false ones

We compared confirmed and unconfirmed deletion calls in the people with the HGSVC3 answer key, the same calls as in the
precision table above (exome: 848 calls, 105 rare; genome, chr1-5: 18,320 calls, 858 rare). "Unconfirmed" includes real
CNVs that the long-read answer key misses, so the differences below are, if anything, underestimated.

The **separation** column says how well a value tells the two groups apart: it is the chance that a random confirmed call has
a better value than a random unconfirmed one. 0.5 is a coin flip, 1 is perfect, and below 0.5 the value points the wrong
way. ClinCNV reports the score (log-likelihood), the number of targets or 1 kb windows, the length and a q-value per call;
the score per target (exome) or per kb (genome) is the score divided by the size.

| Value | Exome, rare calls: median confirmed / unconfirmed | Separation | Genome, rare calls: median confirmed / unconfirmed | Separation | Separation, all calls (exome / genome) |
|---|---|---|---|---|---|
| Length | 6,462 / 270 bp | 0.78 | 3,000 / 2,000 bp | 0.60 | 0.77 / 0.45 |
| Score | 49 / 26 | 0.78 | 86 / 30 | 0.74 | 0.67 / 0.61 |
| Score per target (exome) or per kb (genome) | 25 / 22 | 0.56 | 31 / 22 | 0.67 | 0.41 / 0.63 |
| q-value (lower is better) | 0 / 0.00008 | 0.60 | 0 / 0.00001 | 0.71 | 0.57 / 0.83 |

![Share of confirmed rare calls by score, score per size, q-value and length](images/real_data_germline_true_vs_false_calls.png)

- **Exomes: unconfirmed calls are short.** 60% of unconfirmed rare calls cover a single target (median 270 bp), against 20%
  of confirmed ones. The score and the length separate them about equally well. The **score per target does not help**: a
  single target with a strong drop gets as high a score per target as a real deletion over many targets.
- **Genomes: the score separates best among rare calls**, the score per kb slightly less. The highest 20% of score per kb are
  confirmed less often (53%) than the next group (75%), because about half of them are short homozygous calls.
- **The q-value is the best filter for all genome calls** (separation 0.83). It measures how far the person is from the rest
  of the cohort in that region, so it is high in common, polymorphic regions. Keeping genome calls with q ≤ 0.01 keeps 41% of
  calls and 80% of the confirmed ones, and raises precision from 33% to 64%. Among rare calls almost all q-values are already
  tiny: q ≤ 0.01 removes 13% of rare genome calls but only 1% of the confirmed ones (precision 52% to 58%). In exomes the
  q-value helps little (all calls: 29% to 33% precision, at the cost of 44% of the confirmed calls).
- **Homozygous deletion calls (copy number 0) are confirmed much less often.** Rare genome calls: 10% of 145 homozygous calls
  against 60% of 713 one-copy calls; all exome calls: 19% against 41%. Dropping rare homozygous genome calls would raise
  precision from 52% to 60% while losing 3% of the confirmed calls. We have not yet checked why these calls are unconfirmed.

## Exomes: all 814 Broad exomes as one cohort

The exome numbers above come from the 332 Broad exomes with a long-read answer key, called as one cohort. Calling all 814
Broad exomes together (the same ClinCNV version with `--mosaicism`, `--minimumNumOfElemsInCluster 20`, 11 sample clusters;
27 minutes with 4 threads, 13.4 GB) gives each sample a larger reference set, and the same samples are scored:

| Rare events found (any overlap) | All events | Confirmed by coverage\* | 332-exome cohort (above) |
|---|---|---|---|
| ONT deletions | 319/510 (63%) | 318/406 (78%) | 59% / 74% |
| HGSVC3 deletions | 24/39 (62%) | 24/36 (67%) | 57% / 60% |
| ONT duplications | 240/501 (48%) | 240/381 (63%) | 46% / 61% |

Precision does not drop: 28% of all deletion calls in the HGSVC3 samples are confirmed by long reads (29% before), and 21%
of the rare ones (19% before). So a larger cohort of the same capture kit finds a few more rare CNVs at the same precision.
The duplication answer key was rebuilt for this run (Sniffles2 duplications plus inserted sequence; a tandem insertion that
overlaps a Sniffles2 duplication of the same person by at least 50% is counted once), so it has 501 instead of 507 events.

Secondary check against the short-read SV callset (807 of the exomes, any overlap): rare deletions 2,000/2,670 (75%;
confirmed 80%), rare duplications 1,862/3,143 (59%; confirmed 68%).

## Secondary benchmark: the 1000 Genomes short-read SV callset (genomes)

This is a separate, secondary check and is not mixed with the long-read results above. The answer key is the structural
variant callset that the New York Genome Center made from the same 30x short-read genomes (Byrska-Bishop et al., Cell 2022).
It was called from the same kind of data as ClinCNV's input, so it shows how well ClinCNV agrees with other short-read
callers, not how close it gets to the truth. The long-read answer key above remains the main benchmark.

Same 199 genomes, chromosomes 1-5 and X, same ClinCNV calls as above, same rules for which events are tested (at least one
whole 1 kb window) and what "rare" means (below 1% in the callset). "Confirmed by coverage" here leaves out events
where the carrier's coverage ratio shows no change at all (deletion above 0.90, duplication below 1.10, relative to 1 =
normal). This check is only used for rare events: for common CNVs the cohort median already carries the event, so real
events would be dropped as well.

| Rare events found (short-read answer key) | Events: all → confirmed\* | Found, any overlap: all / confirmed\* | Found, at least 50% reciprocal overlap: all / confirmed\* |
|---|---|---|---|
| Deletions | 5,273 → 4,965 | 86% / 91% | 75% / 80% |
| Duplications | 1,106 → 1,059 | 88% / 91% | 74% / 77% |

The coverage check uses the same coverage that ClinCNV calls from, so the "confirmed" numbers favour ClinCNV. Both columns are
shown for that reason. ClinCNV finds about as many rare short-read duplications as rare long-read duplications (91% against 89%; the two answer keys contain different events, so the comparison is approximate).
For deletions the long-read
answer key gives the higher number (98%), as expected: short-read callers miss and mis-genotype some deletions that long reads
see, and those count against ClinCNV here.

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
`threshold_sweep.py`, `score_chrx.py`, `breakpoint_accuracy.py`, `call_features.py`). Figures:
`helper_scripts/real_data/germline_report_figures.py`, `breakpoint_figures.py`, `fp_figure.py`.
