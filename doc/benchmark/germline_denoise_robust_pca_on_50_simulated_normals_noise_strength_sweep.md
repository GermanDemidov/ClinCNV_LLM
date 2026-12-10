# Germline `--denoise` (robust PCA): 50 simulated normals, three noise levels, strength sweep 0-2

*2026-12-10, master after PR #36.*

**Question.** Does the germline `--denoise` remove systematic noise from normal samples without removing germline CNVs, and which value should be used?

**What the value means.** In germline mode `--denoise` takes any positive real number, not a number of components. ClinCNV runs a robust PCA (`rsvd::rrpca`, in `remove_batch_effects` in `generalHelpers.R`) on the log normalised coverage of the whole cohort. The PCA splits the data into a low-rank part, which is thrown away as noise, and a sparse part, which is kept. Its lambda is `--denoise / sqrt(max(number of targets, number of samples))`. A larger value makes the kept part sparser, so more is removed. A germline CNV is rare and short, so it lands in the sparse part, until the value is so large that the kept part is shrunk too.

**Summary.**
- **0.5-1 works.** The noise goes back to the noise-free level, and the false calls disappear: 1, 7 and 27 at the three noise levels go to 0 at every value from 0.5 to 1. Missed CNVs come back only a little: 99 -> 102 of 137 at the strongest noise.
- **Above 1 it removes real CNVs.** Duplications go first: at 2, even the noise-free cohort keeps only 24 of 47 duplications.
- **0.25 does nothing.** The noise and the calls are the same as without denoising.
- **The reason for the missed CNVs is the noise level estimate.** After denoising the noise is back at the noise-free level, yet at the two stronger noise levels 26-35 CNVs stay missed. ClinCNV estimates the noise level of every region and sample before the denoising and uses those raw estimates for calling, so a CNV still has to stand out against the old noise. The tumor modes re-estimate the noise after denoising; germline does not yet.
- This is one simulated cohort (seed 11), so differences of a few CNVs may be chance.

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

![calls vs. --denoise](images/germline_denoise_calling.png)

| noise | `--denoise` | CNVs found (of 137) | 1/0 (of 63) | 0/0 (of 27) | 2/1 (of 47) | false calls | target sens. / prec. |
|---|---|---|---|---|---|---|---|
| none | 0 | 137 | 63 | 27 | 47 | 0 | 1.000 / 1.000 |
| none | 1 | 137 | 63 | 27 | 47 | 0 | 1.000 / 1.000 |
| none | 1.5 | 136 | 63 | 27 | 46 | 0 | 0.977 / 1.000 |
| none | 2 | 113 | 62 | 27 | 24 | 0 | 0.803 / 1.000 |
| sd 0.1 | 0 | 131 | 60 | 27 | 44 | 1 | 0.966 / 0.980 |
| sd 0.1 | 0.5 | 132 | 60 | 27 | 45 | 0 | 0.982 / 0.994 |
| sd 0.1 | 1 | 132 | 60 | 27 | 45 | 0 | 0.983 / 0.998 |
| sd 0.1 | 1.5 | 119 | 59 | 27 | 33 | 0 | 0.885 / 1.000 |
| sd 0.1 | 2 | 85 | 54 | 27 | 4 | 0 | 0.632 / 1.000 |
| sd 0.2 | 0 | 114 | 50 | 27 | 37 | 7 | 0.875 / 0.920 |
| sd 0.2 | 0.5 | 111 | 51 | 27 | 33 | 0 | 0.872 / 0.995 |
| sd 0.2 | 1 | 111 | 52 | 27 | 32 | 0 | 0.879 / 0.998 |
| sd 0.2 | 1.5 | 88 | 44 | 27 | 17 | 0 | 0.701 / 1.000 |
| sd 0.2 | 2 | 65 | 37 | 27 | 1 | 0 | 0.516 / 1.000 |
| sd 0.3 | 0 | 99 | 46 | 27 | 26 | 27 | 0.775 / 0.818 |
| sd 0.3 | 0.5 | 102 | 48 | 27 | 27 | 0 | 0.797 / 0.996 |
| sd 0.3 | 1 | 102 | 48 | 27 | 27 | 0 | 0.798 / 1.000 |
| sd 0.3 | 1.5 | 75 | 39 | 27 | 9 | 0 | 0.593 / 1.000 |
| sd 0.3 | 2 | 60 | 31 | 27 | 2 | 0 | 0.475 / 1.000 |

The full sweep has 0.25, 0.75 and 1.25 as well. 0.25 is identical to no denoising in every cohort, 0.75 lies between 0.5 and 1, and 1.25 between 1 and 1.5 (see the plot).

**Recommendation.** Use `--denoise 1` (0.5-1) for noisy germline cohorts. It removes the false calls of systematic noise and changes nothing on clean data. Values above 1 lose real CNVs. To recover the CNVs that the noise hides, ClinCNV would have to re-estimate the noise levels after denoising, as the tumor modes do.

## Reproduce

```
python3 helper_scripts/simulate_cohorts.py --out gclean --cohorts germline --n 50 --seed 11
python3 helper_scripts/simulate_cohorts.py --out gn0.2 --cohorts germline --n 50 --seed 11 --germline-noise-factors 3 --somatic-noise-sd 0.2
Rscript clinCNV.R --normal gn0.2/germline/normal.cov --bed gn0.2/bed.bed --out res_gn0.2_1 --hg38 --noPlot --denoise 1 --folderWithScript $PWD
python3 helper_scripts/compare_simulation.py --sim gn0.2 --mode germline --res res_gn0.2_1
Rscript helper_scripts/germline_denoise_check.R gn0.2 gclean chk02          # noise and signal before calling (~1 min)
python3 helper_scripts/germline_denoise_plots.py --out doc/benchmark/images --check "noise sd 0.2=chk02" --genome chk02:GL26 --sweep sweep_results.tsv
```
