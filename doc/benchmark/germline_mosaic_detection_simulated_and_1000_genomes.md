# Germline mosaic detection (`--mosaicism`): simulated cohorts and 1000 Genomes exomes

## In short

- **What it finds.** Large losses and gains of one copy that are present in only part of the cells (mosaicism, clonal hematopoiesis, cell-culture aneuploidies), mosaic copy-neutral LOH, and runs of homozygosity (ROH). Events must cover at least 250 regions (exome targets or genome bins).
- **Simulated data.** All 22 simulated events present in 20% or more of the cells were found, plus 4 of 10 events at 10%. ROH were found when they had at least 50 SNVs (22 of 28). There were no false calls in 90 simulated samples, including noisy, wavy and low-depth samples and samples from two batches.
- **Real exomes (200 samples of 1000 Genomes).** 7 samples have calls. Four are clear and confirmed by the BAF: a gain of chr11 in 40% of the cells, a 20q loss in 13%, and whole-chrX losses in 15% and 23% of the cells in HG00732 (a known mosaic chrX loss, the positive control) and NA20769. The two chrX losses need coverage and BAF together: neither signal is strong enough alone. Three low-level calls (6-18% of the cells) are not supported by the BAF and are likely false or at the limit of detection.
- **Coverage and BAF are segmented together.** One segmentation uses both signals, and both are checked against the sample's own noise and against the other samples. Real BAFs have artefacts (the same loci in every sample, single loci with extreme SNVs); without these checks every sample with BAFs got 4-16 false copy-neutral LOH calls, with them none. Give BAF files or VCFs for all samples.
- **Cost.** About 2-5 seconds per exome sample. For one genome against 199 others, 73 seconds (+3%) and 0.5 GB more peak memory (measured with the first version of the module, coverage only). The germline calls are the same with and without `--mosaicism`.
- **How to run it:** [germline manual](../germline_CNV_analysis.md#mosaic-cnvs-mosaic-copy-neutral-loh-and-runs-of-homozygosity---mosaicism).

## Cohorts

- **sim-mosaic-clean**: 40 simulated exome-like samples (60,000 targets, GRCh38 GC profile), sequenced with a realistic level of systematic noise (noise factor 3). 10 samples carry a mosaic loss, gain or copy-neutral LOH of at least 250 targets in 10%, 20%, 30% or 50% of the cells. 5 samples carry ROH of at least 150 targets. All samples have BAF files (heterozygous and homozygous-alternative SNVs). Made with `helper_scripts/simulate_cohorts.py --n 40 --targets 60000 --seed 3 --cohorts germline --mosaic-samples 10 --roh-samples 5 --germline-bafs --germline-noise-factors 3`.
- **sim-mosaic-batches**: the same design with another seed (`--seed 5`), two sequencing batches (`--batches 2`) and 10 extra outlier samples (`--outliers 10`: noisy, wavy and low-depth samples), 50 samples in total.
- **1000G-exomes-BI**: the 200 1000 Genomes phase 3 exomes sequenced at the Broad Institute (GRCh37, one capture kit; coverage of 193,508 targets). The samples are from lymphoblastoid cell lines, so cell-culture aneuploidies are expected. BAF files were made for 9 samples: the 6 with calls in a coverage-only run, HG00732 (a known mosaic chrX loss in its genome data), NA20769 (lowest chrX coverage among the women) and 2 samples without calls (HG00117, HG00123). They were counted from the exome BAMs at common SNPs (gnomAD AF >= 1%) in the targets (`baf_extractor.py germline`), 170,000-214,000 SNVs per sample.
- **1000G-genomes**: 199 of the 30x 1000 Genomes genomes (GRCh38, 1 kb bins, chr1-5, X and Y), used for the run time and for HG00732.

## Simulated data

Both simulated cohorts together (calls compared with `helper_scripts/compare_mosaic.py`; an event counts as found when a call of the same type covers at least half of it):

| event | 10% of cells | 20% | 30% | 50% |
|---|---|---|---|---|
| mosaic loss | 3/6 | - | 3/3 | 5/5 |
| mosaic gain | 0/2 | 3/3 | 2/2 | 2/2 |
| mosaic copy-neutral LOH | 1/2 | 2/2 | 5/5 | - |

- Runs of homozygosity: 22/28 found. The 6 missed ones had fewer than 50 SNVs (`--rohMinSNVs`).
- False calls: 0 in 90 samples. No sample was flagged as noisy, not even the noisy, wavy and low-depth outliers.
- Without `--mosaicism`, all outputs of sim-mosaic-clean are identical to the version before the mosaic code was added.

## 1000 Genomes exomes

Command (BAF files of 9 samples in `bafs/`; the other 191 samples were analysed from coverage only):

```
Rscript clinCNV.R --normal bi200_targets.cov --bed bi_targets_grch37_gc.bed --out out --lengthG 0 \
  --numberOfThreads 4 --noPlot --mosaicism --bafFolder bafs \
  --par "chrX:60001-2699520;chrX:154931044-155260560"
```

All calls (all `PASS`). The copy number and cell fraction come from the coverage. "BAF" says whether the allelic imbalance of the heterozygous SNVs agrees: `baf_z_sample` compares it with blocks of as many SNVs elsewhere in the same sample, `baf_z_cohort` with the same region in the other 8 samples with BAFs (not available on chrX, where fewer than 5 other women have BAFs):

| sample | event | copy number | cells (coverage / BAF) | coverage z (sample / cohort) | BAF z (sample / cohort) | verdict |
|---|---|---|---|---|---|---|
| HG02634 | whole chr11 gain | 2.40 | 40% / 41% | 47 / 35 | - / 16 | real |
| HG03521 | chr20:31.3-49.5 Mb loss (20q) | 1.87 | 13% / 18% | 5.3 / 5.6 | 1.7 / 5.4 | real; 20q loss is a typical culture/clonal event |
| HG00732 | whole chrX loss | 1.85 | 15% / 23% | 13.9 / 3.0 | 4.9 / - | real: positive control, the genome shows the same loss in 35% of the cells; found by coverage and BAF together |
| NA20769 | whole chrX loss | 1.77 | 23% / 28% | 16.7 / 4.8 | 4.3 / - | real; the woman with the lowest chrX coverage of the cohort; found by coverage and BAF together |
| HG03455 | whole chr12 gain | 2.09 | 9% / 15% | 9.1 / 7.1 | - / 0.5 | possible; trisomy 12 is a typical culture event, too few cells for the BAF |
| HG00133 | whole chr12 gain | 2.06 | 6.5% / 10% | 5.2 / 5.2 | - / 0.1 | at the limit; likely false |
| HG01167 | chr7:114-135 Mb loss | 1.82 | 18% / 20% | 8.8 / 6.5 | 2.2 / 0.7 | likely false: at 18% the BAF should show it |

("-": not computed; for whole chromosomes there are too few blocks of that many SNVs elsewhere in the sample.) The two other samples with BAFs (HG00117, HG00123) have no calls. No sample was flagged as noisy.

The women of this cohort lose chrX in culture quite often, so the coverage of chrX varies much between the women and `z_cohort` is low (3.0 and 4.8) even for clear losses. Coverage alone (both z-scores at least 5) would miss both chrX losses; together with the BAF (both signals at least 2, combined (coverage + BAF) / sqrt(2) at least 5) they are found.

Whole-sample view of HG02634 and the zoomed views of each call (black line: running median of the copy number; lower panel: BAF, heterozygous SNVs around 0.5; shaded: calls, darker: ROH). In a real mosaic loss or gain the heterozygous BAFs split into two bands around 0.5. At 10-20% of the cells the split is small, about 0.03-0.05, so the BAF cell fraction is more useful as a number than to the eye.

![HG02634 whole sample](images/mosaic_1000g_exome_HG02634.png)

![HG02634 chr11](images/mosaic_1000g_exome_HG02634_chr11.png)

![HG03521 chr20](images/mosaic_1000g_exome_HG03521_chr20.png)

![HG00732 whole sample](images/mosaic_1000g_exome_HG00732.png)

![HG00732 chrX](images/mosaic_1000g_exome_HG00732_chrX.png)

![NA20769 chrX](images/mosaic_1000g_exome_NA20769_chrX.png)

![HG03455 chr12](images/mosaic_1000g_exome_HG03455_chr12.png)

![HG00133 chr12](images/mosaic_1000g_exome_HG00133_chr12.png)

![HG01167 chr7](images/mosaic_1000g_exome_HG01167_chr7.png)

A sample without calls, for comparison:

![HG00123 whole sample](images/mosaic_1000g_exome_HG00123.png)

### How the BAF is used, and why it has to be checked against the sample and the cohort

Coverage and BAF are segmented together: for every window and every state (normal; loss, gain or copy-neutral LOH in 2-100% of the cells) the coverage and BAF log-likelihoods are added, and the Viterbi algorithm finds the most likely sequence of states. Every segment is then checked against the sample's own noise and against the cohort, for the coverage and for the BAF (details in the [germline manual](../germline_CNV_analysis.md#how-the-events-are-found)).

The checks are what make the BAF usable on real data. The development went through these steps on the 9 exomes with BAFs:

| version | false copy-neutral LOH | chrX losses (HG00732, NA20769) |
|---|---|---|
| separate BAF scan, BAF compared with nothing | 4-16 per sample, all 7 samples with BAFs flagged noisy | - |
| separate BAF scan, BAF compared with the same windows of the other samples | 0 | HG00732 only (through the BAF alone) |
| joint segmentation, BAF compared with the cohort | 6, at 7-32% of the cells | both |
| joint segmentation, BAF also compared with the sample's own BAF noise | 2 (HG00117 chr7, HG00133 chrX), each from a single locus with many extreme SNVs | NA20769 only |
| **final: as above, and the evidence of a single SNV capped** | **0** | **both** |

The artefacts were at the same loci in every sample: chr1:12.8-17 Mb (PRAMEF segmental duplications), 1q21, HLA on chr6, the immunoglobulin loci on chr2, chr14 and chr22 (rearranged in lymphoblastoid cell lines), the KIR/LILR cluster on chr19 and 7q11.23. These are paralogous sequences and cell-line artefacts, not mosaicism.

### Runs of homozygosity

Total ROH length in the 9 exomes: 7-135 Mb, in 10-46 segments. Most segments are a few Mb long and lie in regions of low diversity, as expected for outbred people. The longest are a 20.6 Mb and a 14.5 Mb segment in HG00117 (chr17 and chr1). Before ROH were split at gaps of more than 3 Mb without SNVs, several ROH spanned centromeres (for example chr1:119-145 Mb); this is fixed. No consanguineous sample was available to test the high end.

## Run time and memory

| data | without `--mosaicism` | with `--mosaicism` |
|---|---|---|
| one exome (HG02634) against 200, 1 thread, cloud Xeon 2.1 GHz | 260 s | 254 s (mosaic step about 2 s; with the joint segmentation and BAFs about 5 s) |
| one genome (HG00732) against 199, chr1-5 + X + Y in 1 kb bins (1.2 million bins), 1 thread, AMD Ryzen 5 3600 | 23.4 min, 17.3 GB | 24.1 min, 17.8 GB |
| 200 exomes, 4 threads, with 9 BAF files | | 9-12 min |

The germline calls (`_cnvs.tsv`, `_cnvs.seg`) were identical with and without `--mosaicism` in both single-sample runs. The genome run (coverage only, no BAF) found HG00732's chrX loss as one copy lost in 35% of the cells (copy number 1.65, z_sample -123, z_cohort -23).

Making the BAF files is the slow part: downloading a 1000 Genomes exome BAM (5-30 GB) and counting about 200,000 panel SNVs took about 5-15 minutes per sample. With your own data, the VCFs (converted automatically) or local BAMs are much faster.

## Limits

- Events below about 15% of the cells are at the limit. Look at the plot and the BAF before trusting them.
- The genome numbers (run time, HG00732) were measured with the first version of the module (separate coverage segmentation); the joint segmentation has not been run on genomes yet.
- A copy-neutral LOH can only be called with BAF files, and the BAF comparison needs BAF files for at least 5 other samples.
- Lymphoblastoid cell lines (1000 Genomes) gain and lose chromosomes in culture. Calls in these data are a mix of real culture events and false calls, so they are not a clean truth set.
- Genomes with BAFs have not been tested yet.
