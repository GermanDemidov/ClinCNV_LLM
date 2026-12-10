# Systematic noise removal (`--denoise`) in tumors: performance on simulated cohorts

*Updated 2026-12-10, current master (after the baseline fix in [diploid_baseline_arm_choice_fix_in_very_aneuploid_tumors.md](diploid_baseline_arm_choice_fix_in_very_aneuploid_tumors.md)).*

**Question.** Can systematic noise be removed from tumor coverage without removing or shrinking CNAs, including whole chromosomes and CNAs that are recurrent in the cohort? **Answer:** yes, with the high-pass version that `--denoise` uses in tumor-normal and tumor-only mode (how it works: [somatic manual](../somatic_CNA_analysis.md#denoising---denoise)).

**Summary.**
* The CNA-safe denoising keeps 95-100% of the log-ratio signal of every class of CNA, also whole chromosomes and CNAs in 80% of the tumors, and brings the noise back to the noise-free level.
* In full runs on noisy cohorts it recovers most of the CNAs that the noise hid: on the 40-pair benchmark cohort, target sensitivity 0.924 -> 0.975 (noise-free 0.983), focal CNAs 0.84 -> 0.99. Precision is unchanged.
* Clone structures and copy numbers do not get better with denoising; they change in a few tumors in both directions (n/1 in a clone vs. (n+1)/1 in a smaller clone). On noise-free cohorts it removes 0 or 1 component (the noise of the cohort median); the calls stay practically the same, but the clone structure changed in a few tumors (+2, -3, 0 out of 25/25/40). Use `--denoise` when the data are noisy, not by default.
* The germline `--denoise` (robust PCA) is not used for tumors: CNAs shared by many tumors are low rank and it removes them. How it works on normal samples: [germline section](#germline-robust-pca---denoise-on-normal-samples).
* Not covered: smooth genomic waves (they look like CNAs along the genome), off-target data and chrX/chrY (not denoised), real data.

## Cohorts

Each cohort below is simulated twice with the same seed, once noise-free and once noisy, with off-targets off. For each label, a plain description comes first, then the simulator options.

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

**Tumor-only cohort (25 tumors, 25 normals).**
- *In words.* These tumors are like the realistic ones, for testing `--onlyTumor`. They are called against the 25 normals (normal background) or against themselves (tumor background).
- *Technical.* The options are the realistic ones with `--cohorts tumor_only`. The cohort is simulated alone, so its noise-free and noisy versions share the CNAs. Purity is 0.40-0.94. 11 tumors have 1 clone and 14 have 2. The altered fraction of the genome is a median of 20% (10-32%).

How often each region is altered in this cohort (from the truth; a subclonal CNA counts too, copy-neutral LOH 2/0 counts as neither):

![cohort_tumor_only CNA frequency](images/cohort_tumor_only_cna_frequency.png)

A representative tumor, TO15 (share of the genome with a gain or loss 17%, cohort median 17%; tumor-only with the normal background, current version, noise-free). Top: log2 ratio per target (grey), truth (blue) and ClinCNV calls (red). Then the tumor BAF, and the truth and the calls coloured by clonality. Tumor-only: the ratio is the tumor against the median of the normals, and the BAF panel shows all SNVs that are not homozygous in the tumor.

![cohort_tumor_only example](images/cohort_tumor_only_example_TO15_T.png)

**Noise-free and noisy.**
- *In words.* A noise-free cohort has only random read-count noise plus capture differences that every sample shares; the shared part cancels when a tumor is divided by its normal or by the cohort median. A noisy cohort holds the same tumors with the same CNAs, plus systematic noise that differs between samples. Each sample is affected, to its own degree, by a few lab effects (think of capture batches or library quality), and all tumors share one more effect (as if the tumors were FFPE and the normals blood). This roughly doubles the scatter of the log ratios. The noise changes from one target to the next and has no smooth part: it contains no genomic waves.
- *Technical.* `--somatic-noise-factors 3 --somatic-noise-sd 0.1 --tumor-batch-sd 0.1`.
  - The log capture efficiency of a sample is w1 x P1 + w2 x P2 + w3 x P3, plus T for tumors.
  - P1-P3 and T are drawn once per cohort, independently for every target, from N(0, 0.1). The weights w are drawn from N(0, 1) for every sample, tumors and normals alike.
  - The noise uses its own random stream, so noise-free and noisy share the same seed and the same CNAs.
  - The median per-sample Qn of the log2 ratio outside CNAs goes from about 0.19-0.20 to 0.37-0.42.

**Tumor-only, normal background and tumor background.**
- *In words.* The tumors are called without their matched normal (`--onlyTumor`), and the BAF comes from the tumor alone. Each tumor is compared with the median of a background cohort. With a *normal background*, that cohort is the simulated normals. With a *tumor background*, it is the tumors themselves and there are no normals at all. A tumor background only works when no region is altered in a large part of the tumors.
- *Technical.* The coverage file holds the background samples and the tumors together, as `--onlyTumor` expects. With a tumor background, the tumors' own coverage file is also passed as `--normal`.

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

Commands:

```
python3 helper_scripts/simulate_cohorts.py --out sim40n --cohorts tumor_normal --n 40 --targets 60000 --max-clones 3 --seed 2 \
  --offtarget-bin 0 --somatic-noise-factors 3 --somatic-noise-sd 0.1 --tumor-batch-sd 0.1      # noise-free: without the last 3 options
python3 helper_scripts/simulate_cohorts.py --out sim_noisy --n 25 --seed 5 --cohorts tumor_normal --offtarget-bin 0 \
  --arm-cnas 3 --recurrent-arms 4 --recurrent-freq 0.5 --somatic-noise-factors 3 --somatic-noise-sd 0.1 --tumor-batch-sd 0.1
# hard: --seed 7 --recurrent-focal 4 --recurrent-freq 0.8; tumor-only: --cohorts tumor_only (simulated alone, so both versions share the CNAs)
```

## Genome-wide view

**What is noise and what is a CNA in these plots.** Every simulated tumor carries CNAs: arm-level, whole-chromosome, recurrent and focal gains and losses. They are in the truth, in the noise-free data and in the noisy data alike, so a whole chromosome or arm that goes up or down is a simulated CNA, never noise. The simulated systematic noise is something else: three per-target profiles drawn independently for each target (sd 0.1), with a random weight per sample, plus one profile shared by all tumors. It changes from one target to the next and has no smooth or arm-level component; in particular it contains no genomic waves, which this denoising does not remove (the running median keeps everything smooth as signal). In the genome plots the blue line is the truth, so everything away from it is noise. The heatmaps show the truth as the first panel and the simulated noise on its own (noisy minus noise-free).

The hard cohort, tumor TN13 (10 recurrent arm/chromosome and focal CNAs). Grey: log2 tumor/normal ratio per target, blue: the expected value of the simulated CNAs (the truth). The noise doubles the scatter; the CNA-safe denoising removes it and leaves every CNA where it was, including the recurrent chr2q gain and chr11 and chr13 losses.

![hard TN13 genome](images/noise_hard_genome_TN13_T.png)

All 25 tumors of the hard cohort in 2 Mb bins. Panel 1 is the truth: every red or blue block there is a simulated CNA, and the same blocks are in the data with noise (2) and without noise (6). Panel 3 is the simulated noise alone (noisy minus noise-free; it also contains the random read-count noise, which nothing removes), panel 4 what the CNA-safe denoising removed (noisy minus denoised). Neither has CNA structure, and the denoised data (5) look like the noise-free data (6).

![hard heatmap](images/noise_hard_heatmap.png)

Per CNA, median log2 ratio after denoising against the noise-free value (all 899 somatic CNAs of the hard cohort). The recurrent CNAs (orange) stay on the diagonal like all others.

![hard signal](images/noise_hard_signal.png)

![hard noise](images/noise_hard_noise.png)

The benchmark cohort (`sim40`, CNAs at random, no recurrent ones), tumor TN07:

![sim40 TN07 genome](images/noise_sim40_genome_TN07_T.png)

![sim40 noise](images/noise_sim40_noise.png)

![sim40 signal](images/noise_sim40_signal.png)

Tumor-only with a tumor background (no normals, the 25 tumors are their own background), tumor TO13, and all 25 tumors as a heatmap (panels as above; TO12, for example, has simulated gains of chr6, chr13q and chr20p, visible in the truth panel). **Why chr1p and chr9q of TO13 do not follow the blue line.** This is not noise, and it is not a plotting error: it is what a tumor background does to recurrent CNAs. The blue line is the truth relative to 2 copies, not ClinCNV segments. In this cohort chr1p is lost in 64% of the tumors and chr9q is gained in about 60% (see the [frequency profile of the tumor-only cohort](#cohorts)). With the tumors as their own background, every tumor is divided by the median of all tumors, and where more than half of them carry the same CNA that median is a loss or a gain, not 2 copies. TO13 has no chr1p loss, so its normal chr1p looks like a gain of about +0.4. TO13 does carry the chr9q gain, so it looks only about half as large as it is. Both shifts are the same in all three panels, so they come from the reference and not from the noise or the denoising. This is why a tumor background should not be used with frequent recurrent CNAs (see the [somatic manual](../somatic_CNA_analysis.md#tumor-only-calling)). Germline CNVs of the tumor are not part of the blue line.

![tumor background TO13 genome](images/noise_tumor_background_genome_TO13_T.png)

![tumor background heatmap](images/noise_tumor_background_heatmap.png)

![tumor background signal](images/noise_tumor_background_signal.png)

## Signal kept, before calling

`helper_scripts/denoise_matrix_check.R` normalises the coverage like ClinCNV and compares, for each true CNA, the median log2 ratio after denoising with the same value in the noise-free cohort ("kept" = median ratio, 1 = untouched; in brackets: fraction of CNAs that moved by more than half of their value). Noise = median per-sample Qn of the log2 ratio outside CNAs.

Hard cohort (tumor-normal):

| | noise | arm | chromosome | recurrent arm/chr | recurrent focal | long | focal |
|---|---|---|---|---|---|---|---|
| noise-free | 0.189 | 1 | 1 | 1 | 1 | 1 | 1 |
| noisy, no denoising | 0.371 | 0.99 | 0.98 | 1.00 | 0.97 | 1.01 | 0.99 |
| noisy, CNA-safe | 0.204 | 1.00 | 0.98 | 0.99 (0%) | 0.95 (0%) | 1.00 | 0.99 |
| noise-free, CNA-safe | 0.186 | 1 | 1 | 1 | 1 | 1 | 1 |

Other cohorts, recurrent arm/chromosome CNAs and noise:

| cohort | noise noisy -> CNA-safe (noise-free) | recurrent arm/chr. kept | long CNAs kept |
|---|---|---|---|
| benchmark `sim40` (no recurrent CNAs) | 0.416 -> 0.208 (0.199) | - | 1.00 |
| realistic | 0.420 -> 0.200 (0.200) | 1.00 | 0.99 |
| tumor-only, normal background | 0.327 -> 0.155 (0.144) | 0.99 | 0.99 |
| tumor-only, tumor background | 0.269 -> 0.162 (0.143) | 1.06 | 0.96 |

With a tumor background the CNA-safe version keeps 96-97% of arm, chromosome and long CNAs (recurrent: 1.06 also without denoising, the background median shift).

Without the masking of short runs, the high-pass version kept only 81% of the recurrent focal CNAs: present in 80% of tumors and no normal, they ride on the component that the tumors share. The number of components is chosen from the singular values of the high-pass residual (1.2 x the largest singular value of pure noise): 4 in every noisy cohort (3 noise profiles + the tumor profile; 3 with a tumor background, where the tumor profile is part of the cohort median), 0 or 1 in the noise-free ones. The 1 is real: the noise of the cohort median that every tumor is divided by.

## Full ClinCNV runs

Current defaults, `--noPlot`, with and without `--denoise 1`. Event recall: >= 50% of the CNA's targets called; CN ok: total copy number right among detected; wrong baseline: target precision < 0.7. Right clone structure: number of clones right and each within 0.05.

### Tumor-normal, benchmark cohort (40 pairs)

| run | wrong baseline | target sens. | target prec. | long recall / CN ok | focal recall / CN ok |
|---|---|---|---|---|---|
| noise-free | 0/40 | 0.983 | 0.991 | 0.985 / 0.976 | 0.981 / 0.962 |
| noise-free, denoise | 0/40 | 0.983 | 0.991 | 0.984 / 0.974 | 0.981 / 0.968 |
| noisy | 0/40 | 0.924 | 0.985 | 0.905 / 0.968 | 0.844 / 0.963 |
| noisy, denoise | 0/40 | 0.975 | 0.986 | 0.975 / 0.954 | 0.988 / 0.962 |

Right clone structure: 32, 32, 30, 31 of 40.

### Tumor-normal, aneuploid cohorts (25 pairs each)

| run | wrong baseline | target sens. | target prec. | arm recall / CN ok | chromosome recall / CN ok | recurrent recall / CN ok | recurrent_focal recall / CN ok | long recall / CN ok | focal recall / CN ok |
|---|---|---|---|---|---|---|---|---|---|
| realistic, noise-free | 0/25 | 0.983 | 0.996 | 0.972 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 | - | 0.937 / 0.974 | 0.990 / 0.929 |
| realistic, noise-free, denoise | 0/25 | 0.982 | 0.996 | 0.972 / 1.000 | 1.000 / 1.000 | 1.000 / 1.000 | - | 0.933 / 0.978 | 0.980 / 0.929 |
| realistic, noisy | 0/25 | 0.949 | 0.988 | 0.944 / 1.000 | 0.988 / 0.963 | 1.000 / 0.966 | - | 0.825 / 0.959 | 0.880 / 0.932 |
| realistic, noisy, denoise | 0/25 | 0.978 | 0.989 | 0.972 / 0.971 | 0.988 / 0.988 | 1.000 / 0.949 | - | 0.922 / 0.954 | 0.980 / 0.959 |
| hard, noise-free | 0/25 | 0.984 | 0.996 | 0.976 / 1.000 | 1.000 / 1.000 | 1.000 / 0.990 | 0.987 / 0.974 | 0.907 / 0.968 | 0.990 / 0.970 |
| hard, noise-free, denoise | 0/25 | 0.984 | 0.994 | 0.976 / 1.000 | 1.000 / 1.000 | 1.000 / 0.990 | 1.000 / 0.949 | 0.909 / 0.959 | 0.990 / 0.990 |
| hard, noisy | 0/25 | 0.958 | 0.991 | 0.976 / 0.976 | 0.989 / 0.965 | 1.000 / 0.981 | 0.722 / 0.947 | 0.792 / 0.935 | 0.840 / 0.952 |
| hard, noisy, denoise | 0/25 | 0.978 | 0.993 | 0.976 / 0.976 | 1.000 / 0.977 | 1.000 / 0.981 | 0.949 / 0.880 | 0.885 / 0.940 | 0.980 / 0.929 |

Right clone structure: realistic 21, 23, 17, 18; hard 20, 17, 19, 19 (same order as the rows).

### Tumor-only (25 tumors)

| run | wrong baseline | target sens. | target prec. | arm recall / CN ok | chromosome recall / CN ok | recurrent recall / CN ok | recurrent_focal recall / CN ok | long recall / CN ok | focal recall / CN ok |
|---|---|---|---|---|---|---|---|---|---|
| normal background, noise-free | 0/25 | 0.982 | 0.985 | 1.000 / 0.976 | 0.987 / 1.000 | 1.000 / 0.780 | - | 0.933 / 0.953 | 0.980 / 0.959 |
| normal background, noise-free, denoise | 0/25 | 0.982 | 0.985 | 1.000 / 0.976 | 0.987 / 1.000 | 1.000 / 0.780 | - | 0.933 / 0.953 | 0.980 / 0.959 |
| normal background, noisy | 1/25 | 0.964 | 0.962 | 1.000 / 0.976 | 0.987 / 0.986 | 0.980 / 0.857 | - | 0.863 / 0.933 | 0.910 / 0.945 |
| normal background, noisy, denoise | 0/25 | 0.981 | 0.986 | 1.000 / 0.929 | 0.987 / 0.959 | 1.000 / 0.800 | - | 0.929 / 0.959 | 0.980 / 0.959 |
| tumor background, noisy | 2/25 | 0.962 | 0.886 | 1.000 / 0.833 | 0.987 / 0.851 | 0.980 / 0.306 | - | 0.859 / 0.915 | 0.910 / 0.945 |
| tumor background, noisy, denoise | 2/25 | 0.981 | 0.878 | 1.000 / 0.929 | 0.987 / 0.797 | 1.000 / 0.380 | - | 0.923 / 0.899 | 1.000 / 0.950 |

Tumor-only is not affected by the baseline fix. With a normal background and no noise, `--denoise` found no noise component and the output is identical.

## Germline robust PCA (`--denoise`) on normal samples

In germline mode `--denoise` runs a robust PCA (`rsvd::rrpca`) on the normalised coverage of the whole cohort. The value scales the robust PCA's lambda: a higher value treats more of the data as low-rank noise and removes more. This is fine for normal samples because a germline CNV is rare and short, so it is not part of the low-rank structure.

**Cohort.**
- *In words.* There are 50 normal samples, each with a few short germline CNVs, simulated twice: once noise-free and once with the same kind of systematic noise as the noisy tumor cohorts above (a few lab effects that hit each sample to its own degree). The noise doubles the scatter of the log ratios.
- *Technical.* `simulate_cohorts.py --cohorts germline --n 50 --seed 11`, with `--germline-noise-factors 3` for the noisy copy.
  - The noise is three per-target profiles with sd 0.1 and a N(0, 1) weight per sample, the same model as `--somatic-noise-factors`.
  - There are 29,099 targets and 137 autosomal germline CNVs: 63 deletions 1/0, 27 homozygous deletions 0/0 and 47 duplications 2/1, each 4-30 targets long.
  - The median per-sample MAD of the log2 ratio against the cohort median is 0.13 noise-free and 0.27 noisy.
  - ClinCNV germline defaults, `--noPlot`, 4 threads, 15-25 s per run.

| | CNVs found | deletions 1/0 | homozygous deletions 0/0 | duplications 2/1 | false calls | target sens. / prec. |
|---|---|---|---|---|---|---|
| noise-free | 137/137 | 63/63 | 27/27 | 47/47 | 0 | 1.000 / 1.000 |
| noise-free, `--denoise 1` | 137/137 | 63/63 | 27/27 | 47/47 | 0 | 1.000 / 1.000 |
| noisy | 131/137 | 60/63 | 27/27 | 44/47 | 1 | 0.966 / 0.980 |
| noisy, `--denoise 1` | 132/137 | 60/63 | 27/27 | 45/47 | 0 | 0.985 / 0.998 |
| noisy, `--denoise 2` | 96/137 | 56/63 | 27/27 | 13/47 | 0 | 0.712 / 1.000 |

**Results.**
- `--denoise 1` changes nothing on noise-free data.
- On noisy data, `--denoise 1` gives back most of the targets that the noise cost (sensitivity 0.966 -> 0.985) and removes the false call. One more CNV is found.
- `--denoise 2` is too strong: it removes real signal, mostly the duplications (44 -> 13 found).
- Use 1 for noisy cohorts. Larger values are risky.
- These germline CNVs are short and change whole copies, so the noise costs little here. Shorter or mosaic CNVs would gain more from denoising.
- In germline mode the noise levels of the regions and samples are estimated before the denoising, so the calls still use the noise level of the raw data. The tumor modes re-estimate them, and germline could do the same.

## What denoising does not fix

* Clone structures and copy numbers of detected CNAs. The changes are mostly n/1 in a clone against (n+1)/1 in a smaller clone, which give nearly the same coverage and BAF and flip in both directions when the input changes slightly (see the `--penaltyUnusualCN` notes in [the main benchmark](somatic_benchmark_40_simulated_tumors_earliest_vs_current_version_tumor_normal_tumor_only_denoise.md)). In the hard cohort the recurrent focal CNAs are found much more often with denoising (0.72 -> 0.95) but their copy number is right less often (0.95 -> 0.88).
* On noise-free data the one component it finds (the noise of the cohort median) is real but small; removing it changed the clone structure of 2-3 tumors per cohort in either direction. A higher threshold for the number of components would avoid that; not changed here.
* Smooth genomic waves, off-target data, chrX/chrY, real data.

## Reproduce

```
Rscript helper_scripts/denoise_matrix_check.R sim_noisy sim_clean tumor_normal dump/realistic   # ~40 s, tables above
python3 helper_scripts/denoise_plots.py --dump dump/realistic --label realistic --out plots --samples TN01_T
python3 helper_scripts/cohort_overview.py --sim sim_clean --res res_clean --label cohort_realistic --label-text "realistic cohort" --out doc/benchmark/images   # frequency profile + example tumor
python3 helper_scripts/simulate_cohorts.py --out gsim_noisy --cohorts germline --n 50 --seed 11 --germline-noise-factors 3   # germline section; noise-free: without the last option
Rscript clinCNV.R --normal gsim_noisy/germline/normal.cov --bed gsim_noisy/bed.bed --out res_g_dn1 --hg38 --noPlot --denoise 1 --folderWithScript $PWD
Rscript clinCNV.R --normal sim_noisy/tumor_normal/normal.cov --tumor sim_noisy/tumor_normal/tumor.cov \
  --pair sim_noisy/tumor_normal/pairs.txt --bafFolder sim_noisy/tumor_normal/bafs --bed sim_noisy/bed.bed \
  --out res_dn --hg38 --noPlot --denoise 1 --folderWithScript $PWD
python3 helper_scripts/compare_simulation.py --sim sim_noisy --mode tumor_normal --res res_dn
```
