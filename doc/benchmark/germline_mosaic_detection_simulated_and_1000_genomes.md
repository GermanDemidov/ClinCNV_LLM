# Germline mosaic detection (`--mosaicism`): simulated cohorts and 1000 Genomes exomes

## In short

- **What it finds.** Large losses and gains of one copy that are present in only part of the cells (mosaicism, clonal hematopoiesis, cell-culture aneuploidies), mosaic copy-neutral LOH, and runs of homozygosity (ROH). Events must cover at least 250 regions (exome targets or genome bins) and be present in at least 10% of the cells (smaller fractions are not reliable).
- **Simulated data.** 21 of 22 simulated events present in 20% or more of the cells were found (the missed one has fewer heterozygous SNVs than `--rohMinSNVs`), plus 4 of 10 events at 10%. ROH were found when they had at least 50 SNVs (21 of 28). One false call in 90 simulated samples: a 15% loss in a low-depth outlier sample, which the BAF does not support.
- **Real exomes (200 samples of 1000 Genomes).** 5 samples have calls. Four are clear and confirmed by the BAF: a gain of chr11 in 40% of the cells, a 20q loss in 13%, and whole-chrX losses in 15% and 23% of the cells in HG00732 (a known mosaic chrX loss, the positive control) and NA20769. The two chrX losses need coverage and BAF together: neither signal is strong enough alone. One call (a chr7q loss in 18% of the cells) is not supported by the BAF and is likely false. No false copy-neutral LOH.
- **Coverage and BAF are segmented together, with ClinCNV's own segmentation** (the same algorithm as for germline CNVs, on a likelihood matrix with mosaic states). One segmentation uses both signals, and both are checked against the sample's own noise and against the other samples. Real BAFs have artefacts (the same loci in every sample, single loci with extreme SNVs); without these checks every sample with BAFs got 4-16 false copy-neutral LOH calls, with them none. Give BAF files or VCFs for all samples.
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
| mosaic loss | 2/6 | - | 3/3 | 5/5 |
| mosaic gain | 1/2 | 3/3 | 2/2 | 2/2 |
| mosaic copy-neutral LOH | 1/2 | 2/2 | 4/5 | - |

- The missed 30% copy-neutral LOH (GL06 chr5, 418 targets) has 46 heterozygous SNVs outside the masked regions, fewer than `--rohMinSNVs` (50).
- Runs of homozygosity: 21/28 found. The missed ones had fewer than 50 SNVs (`--rohMinSNVs`) or were split.
- False calls: 1 in 90 samples (GLO03, a low-depth outlier: chr5 loss in 15% of the cells, coverage z -5.5 / -8.6, BAF not supporting it). No sample was flagged as noisy.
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
| HG02634 | whole chr11 gain | 2.40 | 40% / 41% | 47 / 35 | - / 14 | real |
| HG03521 | chr20:31.3-49.5 Mb loss (20q) | 1.87 | 13% / 20% | 5.3 / 5.6 | 3.9 / 4.6 | real; 20q loss is a typical culture/clonal event |
| HG00732 | whole chrX loss | 1.85 | 15% / 21% | 13.9 / 3.0 | 8.2 / - | real: positive control, the genome shows the same loss in 35% of the cells; found by coverage and BAF together |
| NA20769 | whole chrX loss | 1.77 | 23% / 26% | 16.7 / 4.7 | 6.8 / - | real; the woman with the lowest chrX coverage of the cohort; found by coverage and BAF together |
| HG01167 | chr7:114-135 Mb loss | 1.82 | 18% / 18% | 8.8 / 6.5 | 2.8 / 0.8 | uncertain: the BAF density looks split, but the BAF z-scores are low |

("-": not computed; for whole chromosomes there are too few blocks of that many SNVs elsewhere in the sample.) The two other samples with BAFs (HG00117, HG00123) have no calls. No sample was flagged as noisy. Two whole-chr12 gains in 9% and 6.5% of the cells (HG03455, HG00133), reported by an earlier version, are below the 10% minimum and are no longer reported.

The women of this cohort lose chrX in culture quite often, so the coverage of chrX varies much between the women and `z_cohort` is low (3.0 and 4.8) even for clear losses. Coverage alone (both z-scores at least 5) would miss both chrX losses; together with the BAF (both signals at least 2, combined (coverage + BAF) / sqrt(2) at least 5) they are found.

For every sample with a call: the whole-sample view (black line: running median of the copy number; lower panel: BAF, heterozygous SNVs around 0.5; shaded: calls, darker: ROH), followed by two densities for each call.

- **Left, BAF density.** In a mosaic loss, gain or copy-neutral LOH the heterozygous BAFs no longer form one peak at 0.5 but two peaks at 0.5 ± delta. With 10-40% of the cells the two peaks are close together, so the density uses a bandwidth chosen for small structure (Sheather-Jones, R `bw.SJ`). Heterozygous SNVs with depth at least 20; dotted lines: the BAFs expected for the call.
- **Right, copy-number density** of the regions (as in the ClinCNV coverage track, capped at 4); dotted line: the copy number of the call.
- Coloured line: inside the call (loss red, gain blue, copy-neutral LOH orange). Thick light grey line: the rest of the same chromosome, or all other autosomes when the call covers (nearly) the whole chromosome. The numbers in the legend are SNVs (left) and regions (right).

Made with `helper_scripts/real_data/plot_mosaic_densities.R` (benchmarking helper, not part of ClinCNV).

**HG02634**, chr11 gain in 40% of the cells: clear two BAF peaks, copy number shifted right.

![HG02634 whole sample](images/mosaic_1000g_exome_HG02634.png)

<img src="images/mosaic_1000g_exome_HG02634_chr11_densities.png" alt="HG02634 chr11 densities: gain" width="70%">

**HG03521**, 20q loss in 13% of the cells: a broadened, shouldered BAF peak rather than two separate peaks, as expected at this fraction; copy number shifted left.

![HG03521 whole sample](images/mosaic_1000g_exome_HG03521.png)

<img src="images/mosaic_1000g_exome_HG03521_chr20_densities.png" alt="HG03521 chr20 densities: loss" width="70%">

**HG00732**, whole chrX loss in 15% of the cells: two BAF peaks.

![HG00732 whole sample](images/mosaic_1000g_exome_HG00732.png)

<img src="images/mosaic_1000g_exome_HG00732_chrX_densities.png" alt="HG00732 chrX densities: loss" width="70%">

**NA20769**, whole chrX loss in 23% of the cells: shouldered BAF peak.

![NA20769 whole sample](images/mosaic_1000g_exome_NA20769.png)

<img src="images/mosaic_1000g_exome_NA20769_chrX_densities.png" alt="NA20769 chrX densities: loss" width="70%">

**HG01167**, chr7q loss in 18% of the cells: the BAF density also looks split, but with only about 130 SNVs, and the BAF z-scores against the sample and the cohort (2.8 and 0.8) stay low, so this call remains uncertain rather than clearly false.

![HG01167 whole sample](images/mosaic_1000g_exome_HG01167.png)

<img src="images/mosaic_1000g_exome_HG01167_chr7_densities.png" alt="HG01167 chr7 densities: loss" width="70%">

### False calls in the densities

False calls look different. A real event moves both halves of the heterozygous peak symmetrically away from 0.5; artefacts give a one-sided bump or a flat, smeared distribution (left to right, top to bottom):

- HG00117 chr7:99-101 Mb, a false copy-neutral LOH of an intermediate version (before SNVs closer than 250 bp were counted once): the peak at 0.5 is intact, plus a separate bump at about 0.15 from the dense, reference-biased SNVs of the mucin repeats.
- HG02634 chr14:104-107 Mb, a false copy-neutral LOH of an intermediate version (before SNVs in masked regions were left out): the immunoglobulin heavy-chain locus, rearranged in the cell line, gives a flat spread from 0.1 to 0.7 instead of two peaks.
- Simulated sample GLO03 chr5 (low-depth outlier), the one false call on simulated data, a 15% loss from coverage only: one-sided BAF shoulder, no symmetric split, and only a small shift of the copy number.

<img src="images/mosaic_false_HG00117_chr7_mucin_densities.png" alt="HG00117 chr7 false call" width="49%"> <img src="images/mosaic_false_HG02634_chr14_IGH_densities.png" alt="HG02634 chr14 false call" width="49%">
<img src="images/mosaic_false_sim_GLO03_chr5_densities.png" alt="GLO03 chr5 false call" width="49%">

A sample without calls, for comparison:

![HG00123 whole sample](images/mosaic_1000g_exome_HG00123.png)

### How the BAF is used, and why it has to be checked against the sample and the cohort

Coverage and BAF are segmented together with ClinCNV's own segmentation (as for germline CNVs): for every region and every state (normal; loss, gain or copy-neutral LOH in 10-100% of the cells) the coverage and BAF log-likelihoods are added into one matrix, and the recursive segmentation finds the events. Every segment is then checked against the sample's own noise and against the cohort, for the coverage and for the BAF (details in the [germline manual](../germline_CNV_analysis.md#how-the-events-are-found)).

The checks are what make the BAF usable on real data. The development went through these steps on the 9 exomes with BAFs:

| version | false copy-neutral LOH | chrX losses (HG00732, NA20769) |
|---|---|---|
| separate BAF scan, BAF compared with nothing | 4-16 per sample, all 7 samples with BAFs flagged noisy | - |
| separate BAF scan, BAF compared with the same windows of the other samples | 0 | HG00732 only (through the BAF alone) |
| joint segmentation, BAF compared with the cohort | 6, at 7-32% of the cells | both |
| joint segmentation, BAF also compared with the sample's own BAF noise | 2 (HG00117 chr7, HG00133 chrX), each from a single locus with many extreme SNVs | NA20769 only |
| as above, and the evidence of a single SNV capped | 0 | both |
| ClinCNV's own segmentation instead of the window-based one (tighter segments) | 5 (two at the mucin repeats chr7:100.7 Mb, chr14 IGH, two on Xq) | both |
| **final: SNVs closer than 250 bp count once, SNVs in masked regions left out, events below 10% not reported** | **0** | **both** |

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
