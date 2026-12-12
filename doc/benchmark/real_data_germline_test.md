# ClinCNV on real data: germline CNVs in 1000 Genomes exomes and genomes

This report answers one question: **if a patient carries a rare deletion or duplication, how often does ClinCNV find it?**
"Rare" means the variant is carried by fewer than 1 in 100 people. Most disease-causing CNVs fall into that group.

We tested ClinCNV on publicly available data from healthy people of the 1000 Genomes Project. For the answer key we used
long-read sequencing of the same people: long reads see deletions and duplications directly, so they show which CNVs each
person really carries.

## In short

- **Genomes (WGS): ClinCNV finds 97% of rare deletions** that are visible in the sequencing coverage (87% if every long-read
  call is taken as true), **and 89% of rare duplications** (80%). Deletions of three or more 1 kb windows are found 98-100% of the time.
- **Exomes (WES): ClinCNV finds 72% of rare deletions** (58%) **and 59% of rare duplications** (46%). Deletions covering two
  or more exome targets are found 83-92% of the time.
- The hardest case is a CNV that covers **a single exome target**: about half of those are found. A single target is a
  very small piece of DNA (often about 120-200 base pairs), so the signal is weak.
- About **half of ClinCNV's rare calls are confirmed** by long reads, and many of the rest fall in regions where long-read
  callsets themselves are known to be incomplete. Calls should be reviewed before reporting, as for any CNV caller.

## The data

| Cohort | What it is | Samples | Answer key |
|---|---|---|---|
| **Exome** | 1000 Genomes exomes from one sequencing centre (Broad Institute, Agilent SureSelect capture, data from 2012-2013), median depth 77x | 200 | long reads for 195 of them |
| **Genome** | 1000 Genomes 30x genomes (sequenced around 2019), chromosomes 1-3 only, coverage in 1,000 base pair windows | 199 | long reads for at least 182 of them |

Long-read answer keys: the Oxford Nanopore long-read study of the 1000 Genomes Project (1KG_ONT_VIENNA, about 1,000 people) and
the HGSVC3 assemblies (65 people). How common a variant is in the population was taken from the ONT study.

All data are open access. Calling used ClinCNV 2.0 in cohort mode with `--lengthG 0` (calls of any length allowed; see
"Settings" below).

## Two numbers for every result

Every result is given twice:

1. **All long-read events**: every long-read deletion or duplication counts, as if the answer key were perfect.
2. **Confirmed by coverage**: long-read events that leave no trace at all in the short-read coverage of that person (no
   drop for a deletion, no rise for a duplication) are left out. Such events are most likely errors in the answer key, such as wrong
   genotypes or coordinates that don't match between genome builds. No CNV caller that reads coverage could find them.

The true performance lies between the two numbers, probably closer to the second. For rare deletions in genomes, 12% of the
long-read events showed no coverage change (6% in the HGSVC3 assemblies, which are of higher quality).

## Rare deletions

![Rare deletions found by ClinCNV, by size](images/real_data_germline_rare_deletions_by_size.png)

Size is counted in exome targets (exome) or in 1 kb windows (genome). A deletion is counted only if it covers at least one
whole target or window, because a deletion inside a target can't be measured by coverage.

| Rare deletions found | Exome: all events | Exome: confirmed | Genome: all events | Genome: confirmed |
|---|---|---|---|---|
| ONT answer key | 181/311 (58%) | 181/251 (72%) | 1,350/1,559 (87%) | 1,341/1,377 (97%) |
| HGSVC3 answer key | 20/37 (54%) | 20/35 (57%) | 460/559 (82%) | 455/522 (87%) |

## Rare duplications

![Rare duplications found by ClinCNV, by size](images/real_data_germline_rare_duplications_by_size.png)

| Rare duplications found (ONT answer key) | All events | Confirmed by coverage |
|---|---|---|
| Exome | 133/287 (46%) | 133/226 (59%) |
| Genome | 194/242 (80%) | 174/195 (89%) |

Long-read studies record many duplications as insertions, so the duplication answer key is smaller and less certain than the
deletion key. It combines duplications called directly (Sniffles2) with inserted sequence that copies the neighbouring DNA.

## How many calls, and how many are real

| | Deletion calls confirmed by long reads | Rare deletion calls (seen in only one person) confirmed |
|---|---|---|
| Exome | 31% | 27% (about 10 per exome) |
| Genome, chr1-3 | 38% | 47% (about 18 per person on chr1-3) |

These are lower limits. The long-read answer keys are not complete: they miss part of the real CNVs, especially in
repetitive and highly variable regions (for example KIR, GSTM1 and CFHR1/3). Many of ClinCNV's unconfirmed calls sit
exactly in these regions, and those common CNVs are rarely relevant for diagnostics. Duplication precision can't be measured
fairly yet, because the duplication answer key is far from complete.

## Where ClinCNV is weaker, and why

- **CNVs covering a single exome target.** One target is usually only 120-200 base pairs, so even a perfect deletion changes
  the coverage of just a handful of reads. ClinCNV finds about half of them (54%). Splitting targets into overlapping
  120 bp tiles ([segmentation_before_CNV_calling](https://github.com/GermanDemidov/segmentation_before_CNV_calling))
  doesn't add sensitivity here, but it does produce more calls.
- **Older exome data.** The exome data date from 2012-2013. Capture kits and sequencers have since become more
  uniform, so current clinical exomes should do at least as well.
- **Large duplications in exomes.** Of the rare duplications covering six or more targets, 61% are found in exomes and 99% in
  genomes. We haven't yet checked why exomes miss the rest.
- **Precision.** About half of the rare calls are confirmed. That is typical for read-depth CNV calling and the reason why CNV
  calls are confirmed by an independent method before a clinical report.

## Settings

All numbers above use `--lengthG 0`, which lets ClinCNV report CNVs of any length, down to a single target or window.
ClinCNV's default (`--lengthG 2`) only reports CNVs that span at least three targets or windows. It gives fewer, more certain
calls, but misses almost all single-target exome CNVs: in exomes, 27% of rare deletions found and 54% of calls confirmed,
against 72% and 31% with `--lengthG 0`. For rare-disease diagnostics we recommend `--lengthG 0`. Other settings used:
`--minimumNumOfElemsInCluster 20` (groups samples into batches of similar coverage), plus `--hg38` for the genomes.

Computing time: calling the 200 exomes took 7 minutes (4 threads, 11.5 GB memory). Calling the 199 genomes on chromosomes 1-3
took 2.3 hours (1 thread, 10 GB).

## How to reproduce

Coverage, answer keys and scoring: `helper_scripts/real_data/` (`kg_exome_coverage.py`, `kg_wgs_coverage.sh`,
`build_truth.py`, `build_dup_truth.py`, `flag_truth_exome.py`, `flag_truth_wgs.py`, `score_germline.py`). Figures:
`helper_scripts/real_data/germline_report_figures.py`.
