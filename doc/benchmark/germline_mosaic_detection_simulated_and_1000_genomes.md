# Germline mosaic detection (`--mosaicism`): simulated cohorts, 1000 Genomes exomes and genomes

## In short

- **What it finds.** Large losses and gains of one copy that are present in only part of the cells (mosaicism, clonal hematopoiesis, cell-culture aneuploidies), mosaic copy-neutral LOH, and runs of homozygosity (ROH). Events must cover at least 250 regions (exome targets or genome bins) and be present in at least 10% of the cells (smaller fractions are not reliable).
- **Simulated data.** 21 of 22 simulated events present in 20% or more of the cells were found (the missed one has fewer heterozygous SNVs than `--rohMinSNVs`), plus 4 of 10 events at 10%. ROH were found when they had at least 50 SNVs (21 of 28). One false call in 90 simulated samples: a 15% loss in a low-depth outlier sample, which the BAF does not support.
- **Real exomes (200 samples of 1000 Genomes).** 5 samples have calls. Four are clear and confirmed by the BAF: a gain of chr11 in 40% of the cells, a 20q loss in 13%, and whole-chrX losses in 15% and 23% of the cells in HG00732 (a known mosaic chrX loss, the positive control) and NA20769. The two chrX losses need coverage and BAF together: neither signal is strong enough alone. One call (a chr7q loss in 18% of the cells) is not supported by the BAF and is likely false. No false copy-neutral LOH.
- **All 814 Broad exomes of 1000 Genomes, with BAF.** 74 calls in 62 samples; 32 strong calls in 28 samples: whole-chrX losses, gains of whole chromosomes (chr12 most often, a typical culture aneuploidy), partial gains and losses, and 6 copy-neutral LOH (11q in 61% of the cells, 9p in 45%) that only the BAF can show. 16 small losses at the start of chr11 are a batch artefact. 27 minutes with 4 threads.
- **Real genomes (199 samples of 1000 Genomes, with BAF).** 28 calls in 20 samples after a cohort filter for recurrent artefacts (immunoglobulin kappa locus, chr3 centromere). 11 calls in 8 samples are clear, with coverage and BAF agreeing: whole-chrX losses in 6 women (10-35% of the cells), a 5q gain in 31% and a chr5 loss in 18%. NA20769 has the same chrX loss in its exome and genome. The rest are small (under 3 Mb) calls near 10% of the cells or short copy-neutral LOH, mostly without support from a second signal. The germline calls are unchanged.
- **Coverage and BAF are segmented together, with ClinCNV's own segmentation** (the same algorithm as for germline CNVs, on a likelihood matrix with mosaic states). One segmentation uses both signals, and both are checked against the sample's own noise and against the other samples. Real BAFs have artefacts (the same loci in every sample, single loci with extreme SNVs); without these checks every sample with BAFs got 4-16 false copy-neutral LOH calls, with them none. Give BAF files or VCFs for all samples.
- **Cost.** About 2-5 seconds per exome sample. For one genome against 199 others, 73 seconds (+3%) and 0.5 GB more peak memory (measured with the first version of the module, coverage only). The whole 199-genome cohort with BAF took 747 minutes against 312 without `--mosaicism`, at the same peak memory (18 GB). The germline calls are the same with and without `--mosaicism`.
- **How to run it:** [germline manual](../germline_CNV_analysis.md#mosaic-cnvs-mosaic-copy-neutral-loh-and-runs-of-homozygosity---mosaicism).

## Cohorts

- **sim-mosaic-clean**: 40 simulated exome-like samples (60,000 targets, GRCh38 GC profile), sequenced with a realistic level of systematic noise (noise factor 3). 10 samples carry a mosaic loss, gain or copy-neutral LOH of at least 250 targets in 10%, 20%, 30% or 50% of the cells. 5 samples carry ROH of at least 150 targets. All samples have BAF files (heterozygous and homozygous-alternative SNVs). Made with `helper_scripts/simulate_cohorts.py --n 40 --targets 60000 --seed 3 --cohorts germline --mosaic-samples 10 --roh-samples 5 --germline-bafs --germline-noise-factors 3`.
- **sim-mosaic-batches**: the same design with another seed (`--seed 5`), two sequencing batches (`--batches 2`) and 10 extra outlier samples (`--outliers 10`: noisy, wavy and low-depth samples), 50 samples in total.
- **1000G-exomes-BI**: the 200 1000 Genomes phase 3 exomes sequenced at the Broad Institute (GRCh37, one capture kit; coverage of 193,508 targets). The samples are from lymphoblastoid cell lines, so cell-culture aneuploidies are expected. BAF files were made for 9 samples: the 6 with calls in a coverage-only run, HG00732 (a known mosaic chrX loss in its genome data), NA20769 (lowest chrX coverage among the women) and 2 samples without calls (HG00117, HG00123). They were counted from the exome BAMs at common SNPs (gnomAD AF >= 1%) in the targets (`baf_extractor.py germline`), 170,000-214,000 SNVs per sample.
- **1000G-exomes-BI-814**: all 814 Broad exomes of 1000 Genomes (the 200 above included), BAF files for all of them, one cohort with sample clustering.
- **1000G-genomes**: 199 of the 30x 1000 Genomes genomes (GRCh38, 1 kb bins, chr1-5, X and Y; 103 women, 96 men), lymphoblastoid cell lines like the exomes. BAF files for all 199 from the 1000 Genomes joint VCF (NYGC, 2020): PASS biallelic SNVs with depth at least 10, about 1.3 million per sample.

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

## 1000 Genomes exomes: first test, 200 Broad exomes (9 with BAF)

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

## 1000 Genomes exomes: all 814 Broad exomes with BAF

The same final version on all 814 Broad Institute exomes of 1000 Genomes (GRCh37, 179,000 targets; 2 of the 816 have no
exome alignment), this time with BAF files for every sample, as one cohort (`--minimumNumOfElemsInCluster 20`, 11 sample
clusters). 27 minutes with 4 threads, 13.4 GB peak memory (MacBook Pro).

**Result: 74 calls in 62 samples pass; 15 more were in samples flagged as noisy.** We group them by how much evidence they have.
"Strong" (at least 5 Mb and a BAF score above 10) is our own cut for this report, not a ClinCNV setting.

| group | calls | what they are |
|---|---|---|
| strong | 32 calls in 28 samples | 8 whole-chrX losses (15-56% of the cells); 10 gains of whole chromosomes (chr12 in 4 samples, chr9 in 2, chr11, chrX); 3 partial gains (14q 65%, 20p 61%, 4q end 33%); 5 partial losses (20q, 7q, chr15, chr11, 1q; 12-18%); 6 copy-neutral LOH (11q 61%, 9p 45%, 7p 35%, 1p 24%, chr21 16%, 12q 18%) |
| chr11 start artefact | 16 | nearly the same 0.7-3 Mb loss at the start of chr11 in 16 samples, 14 of them samples that fitted no cluster and were attached to the nearest one: a batch effect, not mosaicism |
| other | 26 | smaller or weaker calls, mostly near 10-15% of the cells without BAF support |

- **Gains of chr12** (4 samples, 11-66% of the cells) are the classic aneuploidy of cultured cells, as expected in
  lymphoblastoid cell lines. The copy-neutral LOH of 11q (61%) and 9p (45%) are clear in the BAF and invisible in the coverage.
- The calls of the 200-exome test above come back: HG02634 chr11 gain (39%), HG03521 20q loss (13%), NA20769 chrX loss (21%),
  HG00732 chrX loss (here only Xq, 15%) and HG01167 7q loss (18%, BAF z against the cohort still low, 1.7).
- Some strong calls have a BAF cell fraction that does not match the coverage (NA19378 chr12: 0.40 from coverage, 0.20 from
  BAF) or BAF z against the cohort below 3 (several chr12 and chr9 gains near 10-15%). They are likely real but should be
  checked by eye.
- The chr11 artefact is in about 2% of the cohort, under the 5% cohort filter for losses. Better clustering (or a cohort filter
  per cluster) would remove it.
- HG00133's chr12 gain of the earlier version (6.5% of the cells) stays below the 10% minimum.

Examples (whole-sample view, then the densities of its call):

**NA18520**, chrX loss in 56% of the cells.

![NA18520 whole sample](images/mosaic_814exomes_NA18520.png)

<img src="images/mosaic_814exomes_NA18520_chrX_200797_densities.png" alt="NA18520 chrX" width="70%">

**HG00623**, chr12 gain in 66% of the cells.

![HG00623 whole sample](images/mosaic_814exomes_HG00623.png)

<img src="images/mosaic_814exomes_HG00623_chr12_309732_densities.png" alt="HG00623 chr12" width="70%">

**NA12889**, copy-neutral LOH of 11q in 61% of the cells: BAF split, coverage unchanged.

![NA12889 whole sample](images/mosaic_814exomes_NA12889.png)

<img src="images/mosaic_814exomes_NA12889_chr11_114117853_densities.png" alt="NA12889 chr11 CN-LOH" width="70%">

**HG01939**, copy-neutral LOH of 9p in 45% of the cells.

![HG01939 whole sample](images/mosaic_814exomes_HG01939.png)

<img src="images/mosaic_814exomes_HG01939_chr9_327976_densities.png" alt="HG01939 chr9 CN-LOH" width="70%">

**NA19454** (a man), 20p gain in 61% of the cells.

![NA19454 whole sample](images/mosaic_814exomes_NA19454.png)

<img src="images/mosaic_814exomes_NA19454_chr20_7886768_densities.png" alt="NA19454 chr20" width="70%">

**NA12341**, 14q gain in 65% of the cells.

![NA12341 whole sample](images/mosaic_814exomes_NA12341.png)

<img src="images/mosaic_814exomes_NA12341_chr14_88414026_densities.png" alt="NA12341 chr14" width="70%">

**HG00146**, one of the 16 chr11 start artefacts: a small coverage drop at the start of chr11 without BAF support.

![HG00146 whole sample](images/mosaic_814exomes_HG00146.png)

<img src="images/mosaic_814exomes_artefact_HG00146_chr11_700123_densities.png" alt="HG00146 chr11 artefact" width="49%"> <img src="images/mosaic_814exomes_artefact_NA19900_chr11_700123_densities.png" alt="NA19900 chr11 artefact" width="49%">

All 32 strong calls, two per row (sample, chromosome, start):

<img src="images/mosaic_814exomes_HG00384_chrX_200797_densities.png" alt="HG00384 chrX 200797" width="49%"> <img src="images/mosaic_814exomes_HG00623_chr12_309732_densities.png" alt="HG00623 chr12 309732" width="49%">
<img src="images/mosaic_814exomes_HG00732_chrX_77266938_densities.png" alt="HG00732 chrX 77266938" width="49%"> <img src="images/mosaic_814exomes_HG00736_chr4_183245169_densities.png" alt="HG00736 chr4 183245169" width="49%">
<img src="images/mosaic_814exomes_HG01167_chr7_114066500_densities.png" alt="HG01167 chr7 114066500" width="49%"> <img src="images/mosaic_814exomes_HG01461_chr21_22696641_densities.png" alt="HG01461 chr21 22696641" width="49%">
<img src="images/mosaic_814exomes_HG01704_chr12_247403_densities.png" alt="HG01704 chr12 247403" width="49%"> <img src="images/mosaic_814exomes_HG01939_chr9_327976_densities.png" alt="HG01939 chr9 327976" width="49%">
<img src="images/mosaic_814exomes_HG02144_chrX_200797_densities.png" alt="HG02144 chrX 200797" width="49%"> <img src="images/mosaic_814exomes_HG02634_chr11_193066_densities.png" alt="HG02634 chr11 193066" width="49%">
<img src="images/mosaic_814exomes_HG02805_chr12_111291143_densities.png" alt="HG02805 chr12 111291143" width="49%"> <img src="images/mosaic_814exomes_HG02805_chr9_286452_densities.png" alt="HG02805 chr9 286452" width="49%">
<img src="images/mosaic_814exomes_HG02805_chrX_200797_densities.png" alt="HG02805 chrX 200797" width="49%"> <img src="images/mosaic_814exomes_HG02855_chr15_38804950_densities.png" alt="HG02855 chr15 38804950" width="49%">
<img src="images/mosaic_814exomes_HG03118_chr12_266626_densities.png" alt="HG03118 chr12 266626" width="49%"> <img src="images/mosaic_814exomes_HG03118_chr12_48393684_densities.png" alt="HG03118 chr12 48393684" width="49%">
<img src="images/mosaic_814exomes_HG03118_chr12_56622777_densities.png" alt="HG03118 chr12 56622777" width="49%"> <img src="images/mosaic_814exomes_HG03521_chr20_30914570_densities.png" alt="HG03521 chr20 30914570" width="49%">
<img src="images/mosaic_814exomes_HG03593_chr7_810031_densities.png" alt="HG03593 chr7 810031" width="49%"> <img src="images/mosaic_814exomes_NA07347_chr1_1021204_densities.png" alt="NA07347 chr1 1021204" width="49%">
<img src="images/mosaic_814exomes_NA12341_chr14_88414026_densities.png" alt="NA12341 chr14 88414026" width="49%"> <img src="images/mosaic_814exomes_NA12889_chr11_114117853_densities.png" alt="NA12889 chr11 114117853" width="49%">
<img src="images/mosaic_814exomes_NA12890_chr11_47843617_densities.png" alt="NA12890 chr11 47843617" width="49%"> <img src="images/mosaic_814exomes_NA18486_chr9_338992_densities.png" alt="NA18486 chr9 338992" width="49%">
<img src="images/mosaic_814exomes_NA18520_chrX_200797_densities.png" alt="NA18520 chrX 200797" width="49%"> <img src="images/mosaic_814exomes_NA19054_chrX_601524_densities.png" alt="NA19054 chrX 601524" width="49%">
<img src="images/mosaic_814exomes_NA19213_chr1_228651984_densities.png" alt="NA19213 chr1 228651984" width="49%"> <img src="images/mosaic_814exomes_NA19378_chr12_274589_densities.png" alt="NA19378 chr12 274589" width="49%">
<img src="images/mosaic_814exomes_NA19454_chr20_7886768_densities.png" alt="NA19454 chr20 7886768" width="49%"> <img src="images/mosaic_814exomes_NA20769_chrX_229391_densities.png" alt="NA20769 chrX 229391" width="49%">
<img src="images/mosaic_814exomes_NA20790_chrX_200797_densities.png" alt="NA20790 chrX 200797" width="49%"> <img src="images/mosaic_814exomes_NA20892_chrX_200797_densities.png" alt="NA20892 chrX 200797" width="49%">

## 1000 Genomes genomes (with BAF)

All 199 genomes were run as one cohort, with coverage and BAF, with the final version of the module (the joint segmentation
described above). Coverage in 1 kb bins on chr1-5, X and Y (1.2 million bins); BAF files from the 1000 Genomes joint VCF
(PASS biallelic SNVs, depth at least 10, heterozygous and homozygous-alternative genotypes, about 1.3 million SNVs per sample).

```
Rscript clinCNV.R --normal wgs199.cov --bed wgs_1kb_gc.bed --out out --lengthG 0 --numberOfThreads 1 --noPlot \
  --par "chrX:10001-2781479;chrX:155701383-156030895" --mosaicism --bafFolder baf199
```

**Cohort filter (after ClinCNV, not part of it).** A call is dropped when calls of the same type overlap it (any overlap) in
at least 5% of the cohort (losses and gains) or 2% (copy-neutral LOH). This removes:

- 24 losses of the immunoglobulin kappa locus (chr2:89.6-91.6 Mb), rearranged in lymphoblastoid cell lines. Their BAF does
  not support a loss (BAF z against the cohort -3 to +5).
- 5 copy-neutral LOH at the chr3 centromere (88-94 Mb), in 2.5% of the samples: the BAFs pile up near 0.1 instead of
  forming two symmetric peaks, the typical picture of paralogous or reference-biased sequence (density below).

**Result: 28 calls in 20 of 199 samples** (17 losses, 7 gains, 4 copy-neutral LOH). The germline calls were identical to
the run without `--mosaicism` in all 199 samples (161,970 calls). No sample was flagged as noisy.

| group | calls | what they are |
|---|---|---|
| clear, coverage and BAF agree | 11 calls in 8 samples | whole-chrX losses in 6 women (10-35% of the cells), a 5q gain in 31% (NA20509), a chr5:57-61 Mb loss in 18% (HG02277) |
| pseudoautosomal region next to a chrX loss | 2 | HG01806 chrX:0.25-1.24 Mb, a loss and a gain, probably artefacts |
| copy-neutral LOH | 4 | small (0.3-0.9 Mb), 14-17% of the cells; BAF only, uncertain |
| small gains and losses near 10% | 11 | 0.3-3 Mb, 10-27% of the cells; 8 have no BAF support and are likely false, 3 are carried mainly by the BAF but with few SNVs (12-64) |

The cell fractions from coverage and from BAF agree for the clear calls (for example HG00732 0.35 and 0.35, NA20509 0.31 and
0.33). NA20769 has the same chrX loss in the exome (23% of the cells) and the genome (21%). HG00732 has 15% in the exome and
35% in the genome: the two were sequenced from different batches of the cell line years apart, and the loss grew in culture.

Each whole-sample view (copy number and BAF; shaded: calls; ROH of at least 1 Mb) is followed by the two densities of each
call (left BAF, right copy number; loss red, gain blue, copy-neutral LOH orange; grey: rest of the chromosome or the other
autosomes), as for the exomes.

**HG00732**, whole chrX loss in 35% of the cells (called in two pieces around the centromere): two clear BAF peaks.

![HG00732 whole sample](images/mosaic_1000g_genome_HG00732.png)

<img src="images/mosaic_1000g_genome_HG00732_chrXp_densities.png" alt="HG00732 chrXp" width="49%"> <img src="images/mosaic_1000g_genome_HG00732_chrXq_densities.png" alt="HG00732 chrXq" width="49%">

**HG00864**, whole chrX loss in 21% of the cells.

![HG00864 whole sample](images/mosaic_1000g_genome_HG00864.png)

<img src="images/mosaic_1000g_genome_HG00864_chrX_densities.png" alt="HG00864 chrX" width="70%">

**HG01806**, chrX loss in 18% of the cells. Two short pieces at the start of chrX (the pseudoautosomal region PAR1, 0.25-1.24
Mb: a loss in 22% and a gain in 55%) are probably artefacts of PAR1 (pseudoautosomal coverage and BAF differ between the
sexes and are noisy).

![HG01806 whole sample](images/mosaic_1000g_genome_HG01806.png)

<img src="images/mosaic_1000g_genome_HG01806_chrX_densities.png" alt="HG01806 chrX" width="70%">

<img src="images/mosaic_1000g_genome_HG01806_chrX_PAR1_loss_densities.png" alt="HG01806 PAR1 loss" width="49%"> <img src="images/mosaic_1000g_genome_HG01806_chrX_PAR1_gain_densities.png" alt="HG01806 PAR1 gain" width="49%">

**HG03517**, whole chrX loss in 13% of the cells: a broadened BAF peak, coverage shifted left.

![HG03517 whole sample](images/mosaic_1000g_genome_HG03517.png)

<img src="images/mosaic_1000g_genome_HG03517_chrX_densities.png" alt="HG03517 chrX" width="70%">

**NA20769**, whole chrX loss in 21% of the cells (two pieces), also found in the exome.

![NA20769 whole sample](images/mosaic_1000g_genome_NA20769.png)

<img src="images/mosaic_1000g_genome_NA20769_chrXp_densities.png" alt="NA20769 chrXp" width="49%"> <img src="images/mosaic_1000g_genome_NA20769_chrXq_densities.png" alt="NA20769 chrXq" width="49%">

**HG00357**, chrX loss in 10% of the cells (two pieces): at the limit. The coverage shift is clear, but the BAF support is weak
(BAF z 6.4 and 2.8; the first piece has a BAF cell fraction of 0.04 against 0.10 from coverage).

![HG00357 whole sample](images/mosaic_1000g_genome_HG00357.png)

<img src="images/mosaic_1000g_genome_HG00357_chrX_0_8Mb_densities.png" alt="HG00357 chrX 0-8 Mb" width="49%"> <img src="images/mosaic_1000g_genome_HG00357_chrX_25_77Mb_densities.png" alt="HG00357 chrX 25-77 Mb" width="49%">

**NA20509**, 5q gain (chr5:132.7-181.3 Mb) in 31% of the cells: the BAF peak broadens (the expected peaks at 0.43 and 0.57
are too close to separate), coverage shifted right.

![NA20509 whole sample](images/mosaic_1000g_genome_NA20509.png)

<img src="images/mosaic_1000g_genome_NA20509_chr5q_densities.png" alt="NA20509 chr5q" width="70%">

**HG02277**, chr5:57.2-60.7 Mb loss in 18% of the cells (776 SNVs, BAF cell fraction 0.17).

![HG02277 whole sample](images/mosaic_1000g_genome_HG02277.png)

<img src="images/mosaic_1000g_genome_HG02277_chr5_densities.png" alt="HG02277 chr5" width="70%">

A sample without calls, for comparison:

![HG00106 whole sample](images/mosaic_1000g_genome_HG00106.png)

### Copy-neutral LOH and small calls (genomes)

The 4 copy-neutral LOH that pass the filter are short (0.3-0.9 Mb) and at 14-17% of the cells. Their BAF densities are
flattened rather than split into two clean peaks, and NA18632 chr3 has a one-sided shoulder like the artefacts. They are
uncertain. Left to right, top to bottom: HG00117 chr2, HG00864 chr2, NA18632 chr3, NA19207 chr5, and one of the five filtered
chr3 centromere calls (HG00357) for comparison.

<img src="images/mosaic_1000g_genome_cnloh_HG00117_chr2_densities.png" alt="HG00117 chr2 CN-LOH" width="49%"> <img src="images/mosaic_1000g_genome_cnloh_HG00864_chr2_densities.png" alt="HG00864 chr2 CN-LOH" width="49%">
<img src="images/mosaic_1000g_genome_cnloh_NA18632_chr3_densities.png" alt="NA18632 chr3 CN-LOH" width="49%"> <img src="images/mosaic_1000g_genome_cnloh_NA19207_chr5_densities.png" alt="NA19207 chr5 CN-LOH" width="49%">
<img src="images/mosaic_1000g_genome_cnloh_filtered_HG00357_chr3_centromere_densities.png" alt="HG00357 chr3 centromere, filtered" width="49%">

The small gains and losses near 10% of the cells. Eight have no BAF support (the BAF density inside is the same as outside):
HG01806 chr1:15.3-17.5 Mb (PRAMEF segmental duplications), HG01527 chr1 and chr2 gains, HG02420 chr1:2-3.7 Mb, HG02410
chr4:49-52 Mb (centromere, no SNVs), NA20847 chr3, NA19189 chr3 and a gain at the IGK locus in NA20867. They are likely
false. Three are carried mainly by the BAF but have few SNVs: HG00313 chr1 gain (12 SNVs), HG01308 chr2 gain (43) and
HG01965 chr1 loss (64). For comparison, the last plot is one of the 24 filtered IGK losses (NA19189).

<img src="images/mosaic_1000g_genome_small_HG01806_chr1_densities.png" alt="HG01806 chr1" width="49%"> <img src="images/mosaic_1000g_genome_small_HG01527_chr1_densities.png" alt="HG01527 chr1" width="49%">
<img src="images/mosaic_1000g_genome_small_HG01527_chr2_densities.png" alt="HG01527 chr2" width="49%"> <img src="images/mosaic_1000g_genome_small_HG02420_chr1_densities.png" alt="HG02420 chr1" width="49%">
<img src="images/mosaic_1000g_genome_small_HG02410_chr4_densities.png" alt="HG02410 chr4" width="49%"> <img src="images/mosaic_1000g_genome_small_NA20847_chr3_densities.png" alt="NA20847 chr3" width="49%">
<img src="images/mosaic_1000g_genome_small_NA19189_chr3_densities.png" alt="NA19189 chr3" width="49%"> <img src="images/mosaic_1000g_genome_small_NA20867_chr2_IGK_densities.png" alt="NA20867 chr2 IGK gain" width="49%">
<img src="images/mosaic_1000g_genome_small_HG00313_chr1_densities.png" alt="HG00313 chr1" width="49%"> <img src="images/mosaic_1000g_genome_small_HG01308_chr2_densities.png" alt="HG01308 chr2" width="49%">
<img src="images/mosaic_1000g_genome_small_HG01965_chr1_densities.png" alt="HG01965 chr1" width="49%"> <img src="images/mosaic_1000g_genome_filtered_NA19189_chr2_IGK_densities.png" alt="NA19189 IGK loss, filtered" width="49%">

### Runs of homozygosity (genomes)

180,569 ROH segments in total (median 137 kb), mostly short background ROH. Of at least 1 Mb: 2,677 in 198 samples; at least
5 Mb: 65 in 39 samples; at least 10 Mb: 20 in 11 samples. The longest are a 64 Mb ROH on chr4 in HG02604 and a 30 Mb ROH on
chr5 in HG02685 (both Punjabi from Lahore, PJL, a population with known consanguinity) and a 47 Mb ROH on chr3 in HG03756
(Sri Lankan Tamil, STU). For a clinical report, ROH of at least 1-2 Mb are the usual cut-off.

## Run time and memory

| data | without `--mosaicism` | with `--mosaicism` |
|---|---|---|
| one exome (HG02634) against 200, 1 thread, cloud Xeon 2.1 GHz | 260 s | 254 s (mosaic step about 2 s; with the joint segmentation and BAFs about 5 s) |
| one genome (HG00732) against 199, chr1-5 + X + Y in 1 kb bins (1.2 million bins), 1 thread, AMD Ryzen 5 3600 | 23.4 min, 17.3 GB | 24.1 min, 17.8 GB |
| 200 exomes, 4 threads, with 9 BAF files | | 9-12 min |
| 814 exomes as one cohort, all with BAF, 4 threads, MacBook Pro | | 27 min, 13.4 GB |
| 199 genomes as one cohort, chr1-5 + X + Y, 1 thread, AMD Ryzen 5 3600 | 312 min, 17.6 GB (germline only) | 469 min, 18.3 GB (first version, coverage only); 747 min, 17.9 GB (final version, with BAF) |

The germline calls (`_cnvs.tsv`, `_cnvs.seg`) were identical with and without `--mosaicism` in both single-sample runs and in the 199-genome cohort run. With BAF the genome cohort takes about 84 seconds more per sample, mostly for reading the BAF files (about 1.3 million SNVs per sample) and building the cohort BAF reference (5 million heterozygous sites); the peak memory does not grow. The genome run (coverage only, no BAF) found HG00732's chrX loss as one copy lost in 35% of the cells (copy number 1.65, z_sample -123, z_cohort -23).

Making the BAF files is the slow part: downloading a 1000 Genomes exome BAM (5-30 GB) and counting about 200,000 panel SNVs took about 5-15 minutes per sample. With your own data, the VCFs (converted automatically) or local BAMs are much faster.

## Limits

- Events below about 15% of the cells are at the limit. Look at the plot and the BAF before trusting them.
- A copy-neutral LOH can only be called with BAF files, and the BAF comparison needs BAF files for at least 5 other samples.
- Lymphoblastoid cell lines (1000 Genomes) gain and lose chromosomes in culture. Calls in these data are a mix of real culture events and false calls, so they are not a clean truth set.
- In genomes, calls near 10% of the cells and short (under 1 Mb) copy-neutral LOH are mostly not supported by a second signal. Trust calls where coverage and BAF agree, and filter recurrent calls across the cohort.
