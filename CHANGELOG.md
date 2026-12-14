# Changelog

## 2.0.0 (2026-12-09)

Developed by German Demidov together with Claude (an AI model by Anthropic), starting from ClinCNV 1.20.0. Input files and the command line are compatible with 1.x. Somatic defaults changed, so somatic results differ from 1.x; germline results are the same except where `--superRecall` is used.

### Runtime and compatibility

- R 4.x support: fixed `if()` conditions on vectors (errors since R 4.2) in the BAF reading and the length-based normalisation, the R version check, Rcpp detection and the stringsAsFactors default of R 4.0.
- Exit with status 1 on input errors.
- `--visulizationIGV` now turns the IGV tracks off as documented (before, the flag had no effect).
- `--numberOfThreads`: germline samples are called in parallel (one forked process per sample) and the cohort-wide steps use parallel workers. If workers can not be started or a worker fails, the run continues sequentially. Sequential and parallel results are identical.
- Germline calling about 6x faster on one thread (README example: 15 min -> 2.5 min, 1.2 min with 4 threads), identical output.
- Germline preprocessing faster for a single sample (`--normalSample`): row-wise quantiles, medians and Qn of the cohort (filtering, location and scale, neighbour correlations) use C++ when Rcpp is available. README cohort with `--normalSample`, one thread: 51 s -> 30 s (1.x: 95 s), identical output. A start-up self-check falls back to the R code if the C++ results ever differ.
- Somatic calling about 10x faster (BAF likelihoods, clone search, segment scoring), identical output. Optional C++ code via `Rcpp`, with an R fallback when Rcpp or a compiler is missing.

### Somatic calling (changes results)

- A tumor may consist of a single clone (1.x always reported at least two).
- BAF likelihood of balanced states (1/1, 2/2) is no longer halved; this removed most false low-clonality LOH and allelic-imbalance calls (target precision 0.835 -> 0.993 on 40 simulated pairs together with the other fixes).
- Purity likelihoods of the second round of CNAs no longer overwrite each other.
- New `--minimumClone` (default 0.15, raw cell fraction); `--minimumPurity` now applies to the main clone and defaults to 20%. Both accept a fraction or a percent.
- New defaults tuned on simulated data: `--clonePenalty` 100 (was 300), `--penaltyHigherCopyOneSegment` 0.003 (was 0.01), `--clonalityForChecking` 0.3 (was 0.4).
- New `--penaltyUnusualCN` (default 100, per CNA): prior penalty for allele-specific states that need two independent events (both alleles changed, except 0/0, 2/0, 2/2; e.g. 3/2, 4/3, 3/3, 3/0). Used in segmentation and in the clone search, tumor-normal and tumor-only. One-allele amplifications (n/1) are not penalised.
- `--penaltyHigherCopy` and `--penaltyHigherCopyOneSegment` replace the misspelled `--pnealtyHigherCopy*`, which still work as aliases.
- Tumor-only: correct expected BAF on male chrX/chrY; homozygous deletions at purity >= 0.8 allowed when the sample has BAF data; BAF expectation for regions without copies left; q-values compared on the CNV's own chromosome.
- BAF heterozygosity test uses each SNV's own overdispersion factor.
- Diploid baseline (tumor-normal): the arms whose BAF is unchanged are now really used; before, all arms were used whenever 6 or more arms passed the BAF test, so in aneuploid tumors a cluster of 1/0 arms could become the baseline (ploidy ~4, everything called). Wrong baselines on simulated aneuploid cohorts 10/50 -> 0/50, see [doc/benchmark/diploid_baseline_arm_choice_fix_in_very_aneuploid_tumors.md](doc/benchmark/diploid_baseline_arm_choice_fix_in_very_aneuploid_tumors.md).
- Off-target data: fixed crashes in tumor-only (no filtered bin) and tumor-normal (chromosomes without off-target bins); the low-coverage filter now uses the off-target bed, the systematically-low-coverage filter is computed on off-target data, and germline/tumor-only off-target coverage is no longer divided by on-target medians.
- `predictWholeGenomeEvent`: columns 2..n are used instead of 2:1.

### Whole genome duplication

- Diploid baseline (tumor-normal): the lowest cluster of BAF-balanced arms only moves the baseline down from the median level, as in tumor-only mode; a balanced level above it is usually 2/2 arms in a tumor with few 1/1 arms. Not with `--WGD`, `--guideBaseline` or `--shiftToTry` 2 or higher. Unchanged on the 40-pair benchmark and the two aneuploid cohorts; better on 15 tumors with 25 arm CNAs each.
- Diploid baseline (tumor-only, with a BAF file): the allele-balanced arms are found as in tumor-normal mode (BAF sites taken as germline SNPs from a common-SNP panel), and the lowest cluster of their coverage medians becomes the baseline when it lies below the median of the chromosome medians (the old baseline), i.e. when the median sat on gained arms. `--guideBaseline` and `--shiftToTry` now work in tumor-only mode too.
- `--WGD` (needs `--tumorSample`, and `--normalSample` in tumor-normal mode): default state 2/2 instead of 1/1, states modelled relative to the 2/2 genome, the heaviest balanced level is the baseline, copy-number penalties and `--penaltyUnusualCN` count from 2/2, output copy numbers are tetraploid and clonalities are cell fractions. Tumor-normal and tumor-only. Without the flag, calls are unchanged (checked on 8 simulated pairs against the previous version).
- `##WGD evidence` header line in tumor-normal and tumor-only output: SNV score (log-likelihood ratio of a 2/2 over a 1/1 baseline from somatic SNVs in CN-neutral regions, read from the optional `<TumorID>_somatic.tsv`, never used for calling), a hint when a clone sits at half of the main clone, Bielski et al. 2018 criterion (major CN >= 2 on > 50% of the autosomes), LOH fraction and ploidy; "whole genome duplication is suspected, try to rerun with WGD flag!" when the score is >= 20, LOH > 0.5 or ploidy > 2.7.
- `##WGD evidence`: the Bielski criterion, LOH fraction and ploidy count only clonal calls (cell fraction >= 0.8 of the highest one among the calls); before, subclonal calls counted as full copy-number states and the criterion fired in 31 of 49 non-doubled CCLE cell lines in tumor-only mode ([real-data tumor-only test](doc/benchmark/real_data_tumor_only_test.md)).
- New `--triploid` (tumor-only and tumor-normal, one tumor): the median coverage level is the 2/1 default state instead of 1/1, purity of the 2/1 cells from the BAF of the arms at that level, absolute copy numbers in the output. New `##Triploid evidence` header line with "a triploid (2/1) baseline is suspected, try to rerun with --triploid flag!" when most arms at the median level have |BAF - 0.5| of 0.13-0.21 ([somatic doc](doc/somatic_CNA_analysis.md#triploid-baseline---triploid)).
- New `##Baseline likelihoods` header line (tumor-normal and tumor-only): after calling, -2 log-likelihoods of reading the baseline level as 1/1, 2/1 or 2/2 from the final segments (coverage, BAF, existing priors, somatic SNVs if given), with a rerun hint for --triploid. Somatic SNVs enter as segment-specific VAF peaks (all multiplicities of the segment's state, Occam-averaged) and choose among the 10 best purity/clone fits of each reading; a 1/1 reading with a subclone at half of the main clone pays --clonePenalty again. On 26 simulated pairs: 8/8 near-triploid, 9/9 diploid, 7/9 WGD right (4/9 without SNVs).
- `##Baseline likelihoods`: a fourth reading, "2/1 at median", when the run moved its baseline below the median coverage level (by more than 1%): the median level read as 2/1, as `--triploid` does, with the same rerun hint. Before, a near-triploid tumor whose baseline was moved down was only read at the moved (truly 2-copy) level and never got the hint. CCLE tumor-only: 16 of 21 near-triploid moved-baseline lines now get it (none before), 2 of 39 near-diploid ones. No other output changes.
- Allele-balanced arms (tumor-only and tumor-normal baseline): a beta-binomial test against the sample's own BAF noise (one overdispersion per sample; per arm, one peak at the heterozygous BAF against two mirrored peaks at BAF ± d, likelihood ratio at chi-squared 0.999) replaces the fixed rule of at most about 5% of SNPs with p < 0.01, which failed balanced arms in noisy exomes. LOH arms and arms with fewer than 16 SNPs never count as balanced. Candidate baseline levels merge within 0.045 (was 0.018) and need 5% of the arms' mass (was 10%). CCLE tumor-only: loss target precision 0.81 -> 0.77, gain 0.65 -> 0.68, 10 of 12 karyotype-triploid lines advised `--triploid` (was 9), no karyotype-diploid line advised; simulations unchanged.
- `##WGD evidence` under `--triploid`: regions without calls count as 2/1 (they counted as 1/1, so the printed ploidy, LOH and Bielski values were wrong), and no WGD rerun hint.
- New report [Working with non-diploid tumors](doc/nondiploid_tumors/README.md) (`helper_scripts/nondiploid_report.py`): replaces the WGD-only focus with WGD and near-triploid tumors, baseline-likelihood table, SNV VAF evidence, default vs flag accuracy and genome plots.
- `--WGD` plots and IGV tracks: copy numbers counted from 2/2 (colours, gain/loss classes, baseline lines), coverage shown as the average copy number over all cells like `CN_change`, clones as cell fractions. Plots without `--WGD` are unchanged.
- Tumor-only accepts `--tumorSample` to call one tumor (same as `--normalSample`).
- `--denoise` in tumor-normal and tumor-only mode (changes results only with the flag): noise components are learned from the high-pass part of the coverage (coverage minus its running median along the genome), so arm-level, whole-chromosome and recurrent CNAs are not removed; their number is chosen from the data. Tumor-normal had no denoising before; tumor-only used the germline robust PCA, which shrinks recurrent and arm-level CNAs, and kept the noise level of the raw data. Benchmark: [doc/benchmark/systematic_noise_removal_performance.md](doc/benchmark/systematic_noise_removal_performance.md).
- `baf_extractor.py pair` and `tumor-only`: `--somatic-vcf` writes the tumor's somatic SNVs (PASS) to `<tumor>_somatic.tsv`.
- `simulate_cohorts.py`: `--wgd-tumors`, `--wgd-pre-fraction`, `--wgd-pre-snv`, `--somatic-snvs`; truth_samples.tsv has a `wgd` column. `--arm-cnas`, `--recurrent-arms`, `--recurrent-focal`, `--recurrent-freq` (arm/chromosome and recurrent CNAs, truth_large_events.tsv), `--somatic-noise-factors`, `--somatic-noise-sd`, `--tumor-batch-sd` (systematic noise in somatic cohorts). `--batches`, `--batch-sd`, `--outliers`: germline cohort with batch effects and low-quality samples (noisy, mixed, low depth, genomic waves), truth in `germline/batches.tsv`.

### Germline

- `--panelGC` now takes a value and is `TRUE` by default (all modes, changes results). With `TRUE`, the estimate of each GC value is shrunk towards a smooth curve over GC, weighted by how many regions it has: GC values with many regions keep their own median (real steps between neighbouring GC values stay), rare extreme GC values are kept and mostly follow the curve. A GC value is removed only with fewer than 3 regions or no GC value with at least 50 regions within 0.05. `--panelGC FALSE` is the unchanged 1.x method; a bare `--panelGC` still means `TRUE`. See [GC normalisation](README.md#gc-normalisation).
- `--denoise` (germline, changes results only with the flag): the noise levels of regions and samples are now estimated again after the robust PCA, as in tumor-only mode; before, calls used the noise level of the raw data, so denoising removed false calls but recovered almost no hidden CNVs. If a very strong value leaves no variation, the raw noise levels are kept with a warning. The value is documented as what it is: a multiplier of the robust PCA's lambda, not a number of components. Benchmark: [doc/benchmark/germline_denoise_robust_pca_on_50_simulated_normals_noise_strength_sweep.md](doc/benchmark/germline_denoise_robust_pca_on_50_simulated_normals_noise_strength_sweep.md).
- `--superRecall` restarts from its given value for every sample instead of carrying a raised threshold over to later samples.
- Clustering (`--minimumNumOfElemsInCluster`): samples that HDBSCAN leaves unclustered, or that fall into a cluster below the minimum size, are attached to the cluster whose median coverage profile normalises them best (lowest trimmed residual noise on the clustering features) instead of the cluster with the smallest median distance in the 2D UMAP plot. Fixed the cluster numbering of the attachment step: when HDBSCAN found no noise samples the last real cluster was reported as outliers, and when there were at least `--minimumNumOfElemsInCluster` noise samples they were not reported as outliers and the noise group could be kept as a cluster of its own. When no cluster reaches the minimum size, all samples form one cluster. Each attachment is printed to the log.

### Mosaic events and runs of homozygosity (germline, `--mosaicism`)

- `--mosaicism` was rewritten: a report-only search for large mosaic losses and gains (one copy at most, at least `--mosaicMinRegions` 250 regions), robust against noisy samples (event must stand out both within the sample and against the cohort; more than `--mosaicMaxChromosomes` 3 affected chromosomes flags the sample as noisy). Most variable regions of the cohort and whole-copy germline calls are masked. Germline calls are unchanged; without the flag all output is identical. The 1.x mosaic states (1.1-2.9 inside the germline caller) are removed.
- With BAF files in `--bafFolder` (created from VCFs if missing, all genotypes): cell fraction from the BAF, mosaic copy-neutral LOH, and runs of homozygosity in `<sample>_ROH.tsv`.
- New outputs `<sample>_mosaic.tsv`, `<sample>_mosaic_cnvs.seg` (IGV), `<sample>_ROH.tsv`, header line `##mosaic events` in `_cnvs.tsv`.
- Simulator: `--mosaic-samples`, `--roh-samples`, `--germline-bafs`; `helper_scripts/compare_mosaic.py` scores the calls, `helper_scripts/plot_mosaic_sample.py` plots a whole sample with copy number and BAF.

### BAF extraction (`helper_scripts/baf_extractor.py`)

- Reads VCFs of any common caller: allele counts from `AD`, VarScan2 `RD`/`AD`, FreeBayes `RO`/`AO`, Strelka2 somatic tier-1 base counts, bcftools `ADF`/`ADR`/`DP4`, Platypus `NR`/`NV`, or `AF`/`VAF`/`FREQ` x `DP`; user-defined fields with `--ref-count-field`/`--alt-count-field`/`--vaf-field`/`--depth-field`. 1.x needed `DP`, `GT` and `AO` or `AF`.
- New modes: `pair` (tumor-normal BAF files at the normal's heterozygous SNVs, tumor counts from a VCF, a multi-sample VCF or the BAM), `tumor-only` (BAF at a panel of common SNPs, from the BAM or a VCF), `build-panel` (common biallelic SNVs from a population sites VCF such as GATK's af-only-gnomad, optionally restricted to a BED). BAM/CRAM counting needs pysam.
- Writes the final 6-column ClinCNV format (the 1.x output needed an `awk` step) and an IGV track `<sample>_baf.igv` for every BAF file. The 1.x call `baf_extractor.py in.vcf out.tsv minQual` still works.
- `helper_scripts/build_snp_panels.sh` builds the hg19 and GRCh38 common-SNP panels for tumor-only in one command, streaming GATK's af-only-gnomad files.
- ClinCNV runs it itself (tumor-normal and tumor-only): a sample without `<sample>.tsv` in `--bafFolder` but with a VCF `<sample>[suffix].vcf(.gz)`, `.gvcf(.gz)` or `.g.vcf(.gz)` there gets its BAF file automatically (`pair` mode when both VCFs of a pair are there, otherwise `vcf` mode, all genotypes for tumors). Samples with neither are analysed without BAFs, as before.
- Manual: [doc/baf_extraction.md](doc/baf_extraction.md); tests: `helper_scripts/test_baf_extractor.py`.

### Testing and documentation

- `helper_scripts/simulate_cohorts.py`, `compare_simulation.py` and `benchmark_report.py`: synthetic cohorts with a known truth, truth comparison and a benchmark report ([doc/simulation_testing.md](doc/simulation_testing.md), [doc/benchmark](doc/benchmark/somatic_benchmark_40_simulated_tumors_earliest_vs_current_version_tumor_normal_tumor_only_denoise.md)).
- `helper_scripts/wgd_report.py`: example report on simulated WGD tumors with diagnostic plots, SNV VAF evidence and calls with and without `--WGD` against truth ([doc/wgd_example](doc/wgd_example/README.md)).
- Unused and unreachable code removed.
- README and manuals rewritten for 2.0.0.

## 1.x

See the history of the original repository, [imgag/ClinCNV](https://github.com/imgag/ClinCNV).
