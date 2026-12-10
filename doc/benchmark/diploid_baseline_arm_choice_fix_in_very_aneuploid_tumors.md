# Diploid baseline: BAF arm filter (2026-12-10)

Tumor-normal mode looks for the diploid baseline among chromosome arms whose BAF is unchanged in the tumor (`determineAllowedChroms`, `somatic/bafSegmentation.R`), then `find_baseline_level` clusters the median log ratios of those arms and, with `--shiftToTry 1`, takes the lowest cluster that holds more than 10% of them.

**Bug.** The arms that pass the BAF test were topped up with the next best ones, up to the 6 best: `evaluated > pvalueShift & evaluated < sort(evaluated)[6]`. When 6 or more arms passed, the 6th smallest score was itself a passing score, nothing lay in between, and the "fewer than 3" fallback replaced the set with all arms. So the BAF filter was dropped exactly when it worked best, in every simulated tumor. In tumors where 1/0 arms make up more than 10% of the arms (recurrent arm losses plus random ones), the lowest cluster was a 1/0 level, and the real 1/1 arms were called 2/2 (ploidy 2.6-4, target precision ~0.3). Example TN03 (hard cohort below): clusters at -0.784 (11%: chr11p, chr11q, chr13q, chr18p, all 1/0 at purity 0.83) and -0.002 (66%, the real 1/1); -0.784 was taken although 30 arms passed the BAF test and the 1/0 arms failed it (99-100% of SNVs significant).

**Fix.** All arms are used only if the passing arms plus the next best ones are fewer than 3 together. Tumors without any unaffected arm still need manual help (`--guideBaseline`, `--shiftToTry`).

## Cohorts

The bug only shows in tumors where many arms are altered, so besides the benchmark cohort `sim40`, two aneuploid cohorts were used. Each was run noise-free and noisy. For each label, a plain description comes first, then the simulator options.

**`sim40`, the benchmark cohort (40 tumor-normal pairs).**
- *In words.* This is a set of "ordinary" tumors with matched normals. The CNAs are scattered at random, so no region is altered in more than a few tumors. Nearly half of the tumors have only a main clone; the others have one or two subclones. About 7% of each tumor's genome is altered (3-11%). There are no arm-level or recurrent events and no systematic noise. The targets are dense (one per 50 kb). The cohort tests segmentation, copy number, purity and clone inference under clean conditions.
- *Technical.* `simulate_cohorts.py --cohorts tumor_normal --n 40 --targets 60000 --max-clones 3 --seed 2`. It has 58,198 targets and 917 somatic CNAs. Purity is 0.42-0.94. 18 tumors have 1 clone, 11 have 2 and 11 have 3. The `--denoise` runs add `--offtarget-bin 0`, which leaves the on-target data unchanged.
- **`sim40n`** is the same 40 tumors with the systematic noise of a noisy cohort (see below).

How often each region is altered in this cohort (from the truth; a subclonal CNA counts too, copy-neutral LOH 2/0 counts as neither):

![cohort_sim40 CNA frequency](images/cohort_sim40_cna_frequency.png)

A representative tumor, TN07 (share of the genome with a gain or loss 6%, cohort median 6%; tumor-normal, current version). Top: log2 ratio per target (grey), truth (blue) and ClinCNV calls (red). Then the tumor BAF, and the truth and the calls coloured by clonality.

![cohort_sim40 example](images/cohort_sim40_example_TN07_T.png)

**Realistic (25 tumor-normal pairs).**
- *In words.* This cohort is closer to a real cancer cohort. Besides the random CNAs of `sim40`, every tumor gains or loses a few whole chromosome arms or whole chromosomes. Four of these arm or chromosome events come back at the same place in about half of the tumors, like the typical arm changes of a cancer type. About a quarter of each tumor's genome is altered.
- *Technical.* `--cohorts tumor_normal --n 25 --seed 5 --arm-cnas 3 --recurrent-arms 4 --recurrent-freq 0.5`, with the default 30,000 targets (29,099) and up to 2 clones.
  - Random arm events: 3 per tumor. Each is a whole arm, or in half of the cases a whole chromosome. States are 1/0, 2/1, 2/0, 2/2 or 3/1; 30% are in a random clone, the rest are clonal.
  - Recurrent events: 4 regions per cohort, each a whole arm (whole chromosome in 30%), alternately a 2/1 gain and a 1/0 loss. They are clonal, and each tumor carries each one with probability 0.5.
  - Purity is 0.43-0.94. 10 tumors have 1 clone and 15 have 2. The altered fraction of the genome is a median of 23% (14-32%).

How often each region is altered in this cohort (from the truth; a subclonal CNA counts too, copy-neutral LOH 2/0 counts as neither):

![cohort_realistic CNA frequency](images/cohort_realistic_cna_frequency.png)

A representative tumor, TN06 (share of the genome with a gain or loss 18%, cohort median 19%; tumor-normal, current version, noise-free). Top: log2 ratio per target (grey), truth (blue) and ClinCNV calls (red). Then the tumor BAF, and the truth and the calls coloured by clonality.

![cohort_realistic example](images/cohort_realistic_example_TN06_T.png)

**Hard (25 tumor-normal pairs).**
- *In words.* This is a stress test with very aneuploid tumors. The recurrent arm and chromosome events are in about 80% of the tumors. There are also four focal events at the same place in about 80% of the tumors: two high amplifications and two homozygous deletions. The altered fraction of the genome has a median of 29%, up to 41%. The cohort is hard for everything that learns from the cohort what "normal" looks like (denoising, a tumor background) and for finding the diploid baseline.
- *Technical.* The options are as for realistic, but with `--seed 7 --recurrent-focal 4 --recurrent-freq 0.8`.
  - Recurrent focal events are 12 targets long, alternately 7/1 and 0/0, and clonal.
  - Purity is 0.40-0.91. 8 tumors have 1 clone and 17 have 2.
  - In the simulated cohort, the recurrent events are chr2q and chr8q gains (2/1), chr11 and chr13q losses (1/0), 7/1 amplifications on chr12 and chr17, and 0/0 deletions on chr13 and chr15.

How often each region is altered in this cohort (from the truth; a subclonal CNA counts too, copy-neutral LOH 2/0 counts as neither):

![cohort_hard CNA frequency](images/cohort_hard_cna_frequency.png)

A representative tumor, TN03 (share of the genome with a gain or loss 25%, cohort median 25%; tumor-normal, current version, noise-free). Top: log2 ratio per target (grey), truth (blue) and ClinCNV calls (red). Then the tumor BAF, and the truth and the calls coloured by clonality.

![cohort_hard example](images/cohort_hard_example_TN03_T.png)

**Noise-free and noisy.**
- *In words.* A noise-free cohort has only random read-count noise plus capture differences that every sample shares; the shared part cancels when a tumor is divided by its normal or by the cohort median. A noisy cohort holds the same tumors with the same CNAs, plus systematic noise that differs between samples. Each sample is affected, to its own degree, by a few lab effects (think of capture batches or library quality), and all tumors share one more effect (as if the tumors were FFPE and the normals blood). This roughly doubles the scatter of the log ratios. The noise changes from one target to the next and has no smooth part: it contains no genomic waves.
- *Technical.* `--somatic-noise-factors 3 --somatic-noise-sd 0.1 --tumor-batch-sd 0.1`.
  - The log capture efficiency of a sample is w1 x P1 + w2 x P2 + w3 x P3, plus T for tumors.
  - P1-P3 and T are drawn once per cohort, independently for every target, from N(0, 0.1). The weights w are drawn from N(0, 1) for every sample, tumors and normals alike.
  - The noise uses its own random stream, so noise-free and noisy share the same seed and the same CNAs.
  - The median per-sample Qn of the log2 ratio outside CNAs goes from about 0.19-0.20 to 0.37-0.42.

### How the simulated data are made

**In words.** None of these cohorts is real data. `helper_scripts/simulate_cohorts.py` builds an exome-like list of targets, gives every sample its own sequencing depth, lets some targets capture better than others in the same way in every sample, and draws read counts. Each normal carries a few short germline CNVs. Each tumor is a copy of its normal with somatic CNAs on top: most of them in the main tumor clone (its cell fraction is the purity) and, in some tumors, part of them in one or two smaller subclones. SNVs at a part of the targets give the B-allele frequencies. Because the truth is known, every call can be checked. The simulation leaves out GC and mappability effects, genomic waves and the artefacts of real tumor-normal pairs, so the absolute numbers are optimistic. What these reports are for is the comparison between versions, modes and settings on the same data.

**Technical details.**
- Targets: 120 bp, equally spaced over all chromosomes of the hg19 cytobands, with centromere bands skipped. `--targets 30000` gives 29,099 targets (about one per 100 kb), `--targets 60000` gives 58,198 (about one per 50 kb).
- Coverage per target: Poisson(depth x efficiency x copy number / 2). The depth of a sample is uniform in 80-150. The efficiency is a per-target factor shared by all samples, so it cancels in the tumor/normal ratio.
- BAF: one SNV in 30% of the targets. In the normal, 60% of them are heterozygous and 40% homozygous alt. Alt reads are Binomial(depth, expected allele fraction).
- Purity is uniform in 0.4-0.95, and a tumor has 1 to `--max-clones` clones, each number equally likely:
  - The second clone has 0.35-0.65 x purity.
  - The third has 0.25-0.4 x purity, at least 0.15 and at least 0.1 below the second, otherwise it is dropped.
  - With 2 clones, 40% of the long CNAs go to the subclone. With 3 clones, the split is 50/25/25%.
- Somatic CNAs in every tumor:
  - 10-30 long CNAs of 2-20 Mb, at random places. Their states are 1/0 and 2/1 (2/7 each), and 2/0, 3/1 and 2/2 (1/7 each).
  - 2 homozygous deletions (0/0) and 2 high amplifications (copy number 8-12), each 10-15 targets long and clonal.
  - A CNA in cell fraction f has the expected copy number (1 - f) x 2 + f x (major + minor).
- Labels such as 1/0 and 2/1 are the major/minor allele copy numbers. A "clone structure" is right when the number of clones is right and every true clone has a call within 0.05 of its cell fraction.

## Before / after

Tumor-normal, 25 pairs each (`sim40`: 40 pairs), cohorts as described above (commands in [systematic_noise_removal_performance.md](systematic_noise_removal_performance.md#cohorts)). "Wrong baseline" = tumors with target precision < 0.7. Event recall and CN from `compare_simulation.py`; clone structure: number of clones right and each within 0.05.

| cohort | wrong baseline | target sens. | target prec. | event recall | CN correct | right clone structure |
|---|---|---|---|---|---|---|
| sim40 (random CNAs, 3 clones), before | - | 0.976 | 0.993 | 0.979 | 0.963 | 32/40 |
| sim40, after | - | 0.983 | 0.991 | 0.985 | 0.973 | 32/40 |
| hard, noise-free, before | 7 | 0.982 | 0.610 | 0.945 | 0.791 | 16/25 |
| hard, noise-free, after | 0 | 0.984 | 0.996 | 0.947 | 0.976 | 20/25 |
| hard, noisy, before | 6 | 0.960 | 0.642 | 0.860 | 0.771 | 15/25 |
| hard, noisy, after | 0 | 0.958 | 0.991 | 0.843 | 0.950 | 19/25 |
| hard, noisy, `--denoise`, before | 7 | 0.977 | 0.612 | 0.922 | 0.749 | 15/25 |
| hard, noisy, `--denoise`, after | 0 | 0.978 | 0.993 | 0.930 | 0.944 | 19/25 |
| realistic, noise-free, before | 3 | 0.985 | 0.720 | 0.957 | 0.885 | 21/25 |
| realistic, noise-free, after | 0 | 0.983 | 0.996 | 0.956 | 0.974 | 21/25 |
| realistic, noisy, before | 2 | 0.953 | 0.791 | 0.875 | 0.905 | 18/25 |
| realistic, noisy, after | 0 | 0.949 | 0.988 | 0.866 | 0.959 | 17/25 |
| realistic, noisy, `--denoise`, before | 2 | 0.978 | 0.794 | 0.944 | 0.896 | 17/25 |
| realistic, noisy, `--denoise`, after | 0 | 0.978 | 0.989 | 0.944 | 0.958 | 18/25 |

The full-run numbers in [systematic_noise_removal_performance.md](systematic_noise_removal_performance.md) are measured with this fix.
