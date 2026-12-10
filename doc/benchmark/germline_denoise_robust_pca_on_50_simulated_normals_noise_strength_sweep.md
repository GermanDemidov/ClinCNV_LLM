# Germline `--denoise` (robust PCA): 50 simulated normals, three noise levels, strength sweep 0-2

*2026-12-10. Calling results with the noise levels re-estimated after denoising (PR #38); the matrix-level check does not depend on that.*

**Question.** Does the germline `--denoise` remove systematic noise from normal samples without removing germline CNVs, and which value should be used?

**Order of the steps.** GC and, for targets of very different length, length normalisation run first (supervised). The robust PCA runs after them on the normalised coverage. After it, the noise level of every region and sample is estimated again from the denoised data.

**What the value means.** In germline mode `--denoise` takes any positive real number, not a number of components. ClinCNV runs a robust PCA (`rsvd::rrpca`, in `remove_batch_effects` in `generalHelpers.R`) on the log normalised coverage of the whole cohort. The PCA splits the data into a low-rank part, which is thrown away as noise, and a sparse part, which is kept. Its lambda is `--denoise / sqrt(max(number of targets, number of samples))`. A larger value makes the kept part sparser, so more is removed. A germline CNV is rare and short, so it lands in the sparse part, until the value is so large that the kept part is shrunk too.

**Summary.**
- **Use `--denoise 1`.** Over three simulated cohort sets (seeds 11-13, 50 samples each), it finds every germline CNV at every noise level. At the strongest noise, CNVs found go from 348 to 451 of 451, and false calls (chrX/Y included) go from 69 to 9. On noise-free data it changes nothing.
- **That needs the noise levels re-estimated after denoising.** Before this change, ClinCNV called against the noise levels of the raw data. Denoising then removed the false calls but found almost no hidden CNVs: 111 and 102 of 137 at noise sd 0.2 and 0.3 with `--denoise 1`, against 137 and 137 now.
- **0.5** finds nearly all CNVs too, but makes many false calls on chrX/chrY: 33 and 72 at noise sd 0.2 and 0.3, pooled. The cause is not known yet. **0.75** finds every CNV, with about twice the false calls of 1. **0.25** does nothing.
- **1.25** made no false calls and missed only 2 CNVs, but it already shrinks the CNVs slightly. **1.5 and 2** lose real CNVs, mostly duplications: at 2, even the noise-free cohort keeps only 24 of 47 duplications.
- Above 1, the noise levels are estimated from the data denoised with strength 1, because a stronger denoising flattens the data (no variation is left from about 1.5 on).
- This is simulated data with 50 samples per cohort. In a test with only 12 samples, denoising found all CNVs but raised the autosomal false calls from 11 to 25.

## Cohort

**In words.** There are 50 normal samples, each with a few short germline CNVs (deletions, homozygous deletions and duplications of 4-30 targets). The same cohort is simulated four times: noise-free, and with weak, medium and strong systematic noise. The noise works like a few lab effects that hit each sample to its own degree (think capture batches or library quality). It changes from target to target and contains no genomic waves. All four versions have exactly the same CNVs.

**Technical.**
- `simulate_cohorts.py --cohorts germline --n 50 --seed 11`, plus `--germline-noise-factors 3 --somatic-noise-sd S` with S = 0.1, 0.2 or 0.3 for the noisy versions.
  - The log capture efficiency of a sample is w1 x P1 + w2 x P2 + w3 x P3. P1-P3 are drawn once per cohort, independently for every target, from N(0, S). The weights w are drawn from N(0, 1) for every sample.
  - The noise uses its own random stream, so the truth is identical.
- There are 29,099 targets (120 bp, one per ~100 kb) and depth 80-150 per sample. Each sample's CNVs are Poisson with mean 3, giving 137 autosomal germline CNVs: 63 deletions 1/0, 27 homozygous deletions 0/0 and 47 duplications 2/1.
- The median per-sample MAD of the log2 ratio against the cohort median, outside CNVs, is 0.13 noise-free and 0.27, 0.48 and 0.61 with noise sd 0.1, 0.2 and 0.3.
- ClinCNV germline defaults with `--noPlot`, and `--denoise` 0 (off), 0.25, 0.5, 0.75, 1, 1.25, 1.5 or 2. That is 32 runs, which took 3 minutes on a 16-core Mac, 7 at a time.

## Noise and CNV signal before calling

`helper_scripts/germline_denoise_check.R` normalises the coverage roughly like ClinCNV and denoises it with the same function that `clinCNV.R` calls. For every value it then measures two things: the noise left outside CNVs, and how much of each CNV's noise-free log2 ratio is kept (median over CNVs with |log2 ratio| >= 0.2).

![noise and signal vs. --denoise](images/germline_denoise_matrix.png)

- Up to 1, the noise falls to the noise-free level (dashed) while the CNVs keep 95-100% of their signal.
- Above 1, the noise drops below the noise-free level and reaches exactly 0 at 1.5. At that point the robust PCA has moved everything except the CNVs into the discarded part. It also shrinks the CNVs themselves: at 2, duplications keep 56% of their log2 ratio and deletions 75%.
- Homozygous deletions (not drawn) stay at 100% at every value.

The five largest CNVs of sample GL26 at noise sd 0.2. Grey: log2 ratio against the cohort median per target. Blue: the true CNV. With noise the single-copy CNVs are hard to see. `--denoise 1` gives back the noise-free picture. `--denoise 2` flattens everything outside the CNVs to exactly 0 and pulls the duplications below their true level.

![zoom on the CNVs of GL26](images/germline_denoise_cnvs_GL26.png)

## Full ClinCNV runs

32 runs per cohort set (4 noise levels x 8 values), 96 in total, run on a 16-core Mac in 8 minutes. False calls are calls that overlap no true CNV, counted separately on the autosomes and on chrX/chrY. No CNVs are simulated on chrX/chrY, so every call there is false.

![calls vs. --denoise](images/germline_denoise_calling.png)

First cohort set (seed 11):

| noise | `--denoise` | CNVs found (of 137) | 1/0 (of 63) | 0/0 (of 27) | 2/1 (of 47) | false calls, autosomes / chrX,Y | target sens. / prec. |
|---|---|---|---|---|---|---|---|
| none | 0 | 137 | 63 | 27 | 47 | 0 / 0 | 1.000 / 1.000 |
| none | 1 | 137 | 63 | 27 | 47 | 0 / 0 | 1.000 / 1.000 |
| none | 2 | 113 | 62 | 27 | 24 | 0 / 0 | 0.807 / 1.000 |
| sd 0.1 | 0 | 131 | 60 | 27 | 44 | 1 / 0 | 0.966 / 0.980 |
| sd 0.1 | 1 | 137 | 63 | 27 | 47 | 1 / 1 | 0.997 / 0.995 |
| sd 0.2 | 0 | 114 | 50 | 27 | 37 | 7 / 3 | 0.875 / 0.920 |
| sd 0.2 | 0.5 | 135 | 61 | 27 | 47 | 1 / 15 | 0.981 / 0.967 |
| sd 0.2 | 0.75 | 137 | 63 | 27 | 47 | 0 / 1 | 0.994 / 0.997 |
| sd 0.2 | 1 | 137 | 63 | 27 | 47 | 1 / 0 | 0.994 / 0.997 |
| sd 0.2 | 1.25 | 137 | 63 | 27 | 47 | 0 / 0 | 0.988 / 1.000 |
| sd 0.2 | 1.5 | 134 | 63 | 27 | 44 | 0 / 0 | 0.957 / 1.000 |
| sd 0.2 | 2 | 97 | 60 | 27 | 10 | 0 / 0 | 0.706 / 1.000 |
| sd 0.3 | 0 | 99 | 46 | 27 | 26 | 27 / 0 | 0.775 / 0.818 |
| sd 0.3 | 0.5 | 136 | 63 | 27 | 46 | 1 / 29 | 0.989 / 0.943 |
| sd 0.3 | 1 | 137 | 63 | 27 | 47 | 2 / 0 | 0.996 / 0.996 |
| sd 0.3 | 2 | 101 | 63 | 27 | 11 | 0 / 0 | 0.720 / 1.000 |

All three cohort sets pooled (seeds 11-13). One sample of seed 12 at noise sd 0.3 is dropped by ClinCNV's own quality check at every value, so that set has 451 CNVs.

| noise | `--denoise` | CNVs found | false calls, autosomes / chrX,Y |
|---|---|---|---|
| none | 0 | 452/452 | 0 / 0 |
| none | 1 | 452/452 | 0 / 0 |
| none | 1.5 | 446/452 | 0 / 0 |
| none | 2 | 387/452 | 0 / 0 |
| sd 0.1 | 0 | 444/452 | 2 / 0 |
| sd 0.1 | 0.5 | 451/452 | 2 / 1 |
| sd 0.1 | 0.75 | 452/452 | 3 / 1 |
| sd 0.1 | 1 | 452/452 | 1 / 1 |
| sd 0.1 | 1.25 | 452/452 | 0 / 0 |
| sd 0.1 | 2 | 372/452 | 0 / 0 |
| sd 0.2 | 0 | 396/452 | 24 / 9 |
| sd 0.2 | 0.5 | 449/452 | 2 / 33 |
| sd 0.2 | 0.75 | 452/452 | 5 / 1 |
| sd 0.2 | 1 | 452/452 | 5 / 0 |
| sd 0.2 | 1.25 | 450/452 | 0 / 0 |
| sd 0.2 | 2 | 359/452 | 0 / 0 |
| sd 0.3 | 0 | 348/451 | 64 / 5 |
| sd 0.3 | 0.5 | 449/451 | 7 / 72 |
| sd 0.3 | 0.75 | 451/451 | 15 / 8 |
| sd 0.3 | 1 | 451/451 | 7 / 2 |
| sd 0.3 | 1.25 | 451/451 | 0 / 0 |
| sd 0.3 | 1.5 | 442/451 | 0 / 0 |
| sd 0.3 | 2 | 357/451 | 0 / 0 |

0.25 is identical to no denoising in every cohort.

Other checks at strength 1:
- A cohort of 29 females and 1 male found 87 of 87 CNVs.
- The noise sd 0.2 cohort with a strong GC bias added found 137 of 137.
- Length normalisation was not tested: all simulated targets are 120 bp.

**Recommendation.** Use `--denoise 1` for germline cohorts of a few tens of samples or more. It removes systematic noise, recovers the CNVs that the noise hid, and changes nothing on clean data. Avoid 0.5 (false chrX/chrY calls) and values above 1.25 (they shrink real CNVs).

## Reproduce

```
python3 helper_scripts/simulate_cohorts.py --out gclean --cohorts germline --n 50 --seed 11
python3 helper_scripts/simulate_cohorts.py --out gn0.2 --cohorts germline --n 50 --seed 11 --germline-noise-factors 3 --somatic-noise-sd 0.2
Rscript clinCNV.R --normal gn0.2/germline/normal.cov --bed gn0.2/bed.bed --out res_gn0.2_1 --hg38 --noPlot --denoise 1 --folderWithScript $PWD
python3 helper_scripts/compare_simulation.py --sim gn0.2 --mode germline --res res_gn0.2_1
Rscript helper_scripts/germline_denoise_check.R gn0.2 gclean chk02          # noise and signal before calling (~1 min)
python3 helper_scripts/germline_denoise_plots.py --out doc/benchmark/images --check "noise sd 0.2=chk02" --genome chk02:GL26 --sweep sweep_results.tsv
```
