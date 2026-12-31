# How to run `ClinCNV` for germline analysis

Germline CNVs detection pipeline of `ClinCNV` may utilize on-target reads coverage (reads that were aligned to the pre-specified and enriched locations in the genome or, in case of whole genome sequencing (WGS), reads that were mapped somewhere in the genome) and off-target reads coverage (even for the perfectly prepared enrichment there is typically a large number of reads that come from regions outside of your pre-specified intervals) as evidence of genomic ploidy. Off-target reads coverage is usually summarised in windows of large size, such as 50KBps or even bigger, since the coverage outside of enriched areas is extremely low and sufficient number of reads is required for usage of number of mapped reads as a marker of underying copy-number.

We suggest the following step by step guide into CNVs detection in different use cases (data after enrichment and WGS, idealy with the smallest amount of PCR cycles as possible):

## Targeted sequencing

1. Simple analysis, having only on-target coverage from the cohort of samples (generation of such files described in the documentation):
`Rscript clinCNV.R --normal normal.cov --bed bedFile.bed`

2. Specifying output folder **(here and until the end of the numbered list instruction you should add the line to the line you got on the previous step)**:
`--out /your/folder`. Folder `normal` will be created in your output folders, results will be put into subfolders, one sample per subfolder.

3. Adding offtarget coverages (does not increase _Sensitivity_ a lot since germline CNVs are rarely as long as off-target window, but improves _Specificity_ efficiently removing CNVs formed by probes standing far away from each other, off-target coverage has to be extracted for *sufficiently large number of samples*, but not necessarily for all the samples from `normal.cov` file):
`--normalOfftarget normalOff.cov --bedOfftarget bedFileOff.bed`

4. Playing with _Sensitivity_ and _Specificity_ balance (increase of the threshold `--scoreG` leads to higher _Specificity_ and lower _Sensitivity_ and vice versa, default value is 20):
`--scoreG 60`

5. Increasing or decreasing minimum length of detected variant (default = 2 data points or bigger, the real number of data points is actually +1 to you specify here, 0 means at least 1 data point):
`--lengthG 0`

6. Increasing the number of CNVs you'd expect to get from that sample (default = 10000, but for WGS samples better make it 1000 or even bigger, when such threshold is exceeded, quality threshold is increased and sample is re-analysed as many times as specified with `--maxNumIter` flag):
`--maxNumGermCNVs 2000 --maxNumIter 5`


7. Dividing your large cohort into several clusters of similar samples for more accurate parameter estimation and speeding the tool up. You specify the minimum size of the cluster (we recommend to keep it in between 20 and 100):
` --minimumNumOfElemsInCluster 50`

   Clusters are found with UMAP and HDBSCAN on the coverage profiles (a plot is written to `clusteringSolution.png`, clustering is skipped with `--noPlot`). No sample is left out: a sample that is not in a cluster of at least this size (an outlier, often a sample of lower quality) is attached to the cluster whose median coverage profile gives it the lowest residual noise, i.e. the cluster in which it will be normalised best. Such samples have `##was it outlier after clustering: TRUE` in their output header, and the log lists the residual noise against every cluster. The result is written to `clusterization_of_samples.tsv`, which can be edited and passed back with `--clusterProvided`.

8. Speeding up the tool by using several cores. Samples are called in parallel, one process per sample, and the cohort-wide steps (normalisation, variance estimation, clustering) are spread over the workers. Results are identical to a sequential run; if parallel workers can not be started (e.g. on Windows), `ClinCNV` runs sequentially:
`--numberOfThreads 4`

9. Optionally, a "super recall" pass: after normal calling, `ClinCNV` also reports CNVs of any length whose score is above this threshold (default 10000, which effectively turns it off). Since version 2.0.0 the threshold restarts from the given value for every sample:
`--superRecall 100`

In the end you will have a command line like:

`Rscript clinCNV.R --normal normal.cov --bed bedFile.bed --out /your/folder --normalOfftarget normalOff.cov --bedOfftarget bedFileOff.bed --scoreG 60 --lengthG 0 --maxNumGermCNVs 2000 --maxNumIter 5 --minimumNumOfElemsInCluster 50 --numberOfThreads 4`

To re-call samples that already have an output folder, add `--reanalyseCohort`; otherwise they are skipped. `--normalSample SampleID` calls one sample only (all samples are still used to estimate the parameters).

## Removing systematic noise (`--denoise`)

Coverage is first corrected for known effects: GC content (see [GC normalisation](../README.md#gc-normalisation) and `--panelGC`) and, if the targets differ much in length, target length. This supervised normalisation always runs. Systematic noise that has no known cause (capture batches, library quality and similar lab effects) can then be removed with `--denoise`. This step is optional, experimental and off by default.

With `--denoise`, ClinCNV runs a robust PCA (`rsvd::rrpca`) on the GC- and length-normalised log coverage of all samples of a cluster. The robust PCA splits the matrix into two parts:
- a low-rank part: patterns shared by many samples, which are thrown away as noise;
- a sparse part: what is particular to a sample and a region, such as a germline CNV, which is kept.

The value is **not a number of principal components**. It is any positive real number, which multiplies the robust PCA's sparsity parameter (lambda = value / sqrt(max(number of regions, number of samples))). A larger value makes the kept part sparser, so more is removed as noise. After denoising, the noise level of every region and sample is estimated again from the denoised data, so CNVs that the noise was hiding can be called.

- **1**: removes systematic noise and changes nothing on clean data. Use 1. (0.75 finds the same CNVs with about twice the false calls; 1.25 made no false calls in the simulations but already starts to shrink CNVs.)
- **0.5**: removes the noise on the autosomes, but gave many false calls on chrX and chrY in noisy simulated cohorts. The cause is not known yet.
- **Below about 0.3**: does nothing.
- **Above 1**: removes real signal too. Duplications go first, because the sparse part is shrunk, and from about 1.5 on everything outside CNVs is set to the baseline. The noise levels are then estimated from the data denoised with strength 1, and ClinCNV prints a warning.

Use it with a cohort of at least a few tens of samples: with 12 simulated samples it found more CNVs but also more false calls. Do not use it to remove CNVs that are frequent in the cohort (polymorphic CNVs); they are low rank and can be removed. Benchmark on simulated cohorts: [benchmark/germline_denoise_robust_pca_on_50_simulated_normals_noise_strength_sweep.md](benchmark/germline_denoise_robust_pca_on_50_simulated_normals_noise_strength_sweep.md). Tumor modes use a different, CNA-safe denoising, see the [somatic manual](somatic_CNA_analysis.md#denoising---denoise).

## WGS

Large genome cohorts need a lot of memory, see [Memory](install.md#memory) for typical use and how to lower it.

For high-coverage (>10X) WGS you should pay special attention to step 6 (may be put the maximum number of expected CNVs equal to 100.000 if you run your dataset for the first time and don't know what to expect). 

For low-coverage WGS (<10X) we would recommend to use window size at least 5KB and minimal size of CNV as 3.

## Polymorphic CNVs 

CNVs whose frequency is larger than 2.5% are usually more difficult to detect using conventional methods. Thus, we detect them using Gaussian Mixture Models. This is a separate routine within the same script. To call such variants, you need to specify

`--polymorphicCalling YES`

If instead of YES you provide the path to the `.bed` file with the coordinates of polymorphic regions, `ClinCNV` will ignore them during the calling.

Otherwise you may get such pictures:

![Polymorphic region][polymorph_call]

Here horizontal lines show different copy-numbers and each dot denotes one sample from the cohort.




## Mosaic CNVs, mosaic copy-neutral LOH and runs of homozygosity (`--mosaicism`)

`--mosaicism` adds a search for **large** events present in only a fraction of the cells: one-copy losses and gains (copy number between 1 and 3, e.g. 2.3 = a gain in 30% of the cells; at least 10% of the cells, smaller fractions are not reliable), and, with BAF files, copy-neutral LOH in a fraction of the cells and runs of homozygosity (ROH, e.g. from consanguinity). It runs after the normal germline calling of every sample and only reports: the germline calls and `_cnvs.tsv` stay exactly as without the flag, apart from one more header line. Whole-copy changes and high copy numbers remain the job of the normal caller. It adds about 2 seconds per exome and about a minute per genome. How well it works on simulated and real data: [benchmark report](benchmark/germline_mosaic_detection_simulated_and_1000_genomes.md).

### Step by step

**1. Coverage and .bed file**, exactly as for normal germline calling (see [Preparing the input files](../README.md#preparing-the-input-files)): one `.cov` table with all samples of the cohort, sequenced with the same kit, and the GC-annotated `.bed` file. Use a cohort of at least 30 samples; mosaic events are judged against the other samples, so more samples give steadier results.

**2. BAF files for every sample of the cohort.** Without BAFs only mosaic losses and gains are found. With BAFs ClinCNV also finds mosaic copy-neutral LOH and ROH, estimates the cell fraction from the allelic imbalance, and finds low-level events that the coverage alone misses (in 1000 Genomes exomes, mosaic chrX losses in 15-23% of the cells were found only with coverage and BAF together). Give BAF files for **all** samples of the cohort, not only the samples you are interested in: real BAFs have artefacts at the same places in every sample (segmental duplications, HLA, and in cell lines the immunoglobulin loci), and ClinCNV removes them by comparing every sample with the others. This needs BAF files of at least 5 other samples; with fewer, false copy-neutral LOH calls at these places are likely.

There are two ways:

a) **From the VCFs (easiest, recommended for genomes).** Copy or link each sample's germline VCF into one folder, named after the sample as in the coverage table (`Sample1.vcf.gz`, `Sample1_germline.vcf.gz`, `Sample1.g.vcf.gz`, ...). ClinCNV converts them into BAF files itself when it starts (with all genotypes; needs `python3`), see [VCFs in the BAF folder](baf_extraction.md#vcfs-in-the-baf-folder).

b) **From the BAMs at common SNPs (recommended for exomes and panels).** A VCF has only the sites where the caller saw a variant; counting the reads at a panel of common SNPs in the BAM also gives the homozygous reference sites, so ROH are found more reliably. Build the panel once (about 10 minutes, see [Building the panels](baf_extraction.md#building-the-panels)) and count every sample (a few minutes per exome; needs `pip install pysam`):

```
helper_scripts/build_snp_panels.sh panels      # panels/common_snps_af0.01_hg19.tsv.gz and ..._GRCh38.tsv.gz
for s in $(cut -f1 samples.txt); do
  python3 helper_scripts/baf_extractor.py germline --panel panels/common_snps_af0.01_hg19.tsv.gz \
      --bed annotated.bed --bam bams/$s.bam --out bafs/$s.tsv --no-igv
done
```

Use the panel of your genome build, and `--reference genome.fa` for CRAM files. The files must be named `<sample>.tsv` with the sample names of the coverage table.

**3. Run ClinCNV** with `--mosaicism` and `--bafFolder`. Recommended command for **exomes** (GRCh37 coordinates of the pseudo-autosomal regions; for GRCh38 use `--par "chrX:10001-2781479;chrX:155701383-156030895" --hg38`):

```
Rscript clinCNV.R --normal normal.cov --bed annotated.bed --out outputFolder --folderWithScript $PWD \
  --lengthG 0 --numberOfThreads 4 \
  --mosaicism --bafFolder bafs --par "chrX:60001-2699520;chrX:154931044-155260560"
```

For **genomes** (1 kb bins, GRCh38):

```
Rscript clinCNV.R --normal normal.cov --bed bins_1kb.bed --out outputFolder --folderWithScript $PWD \
  --numberOfThreads 4 --hg38 \
  --mosaicism --bafFolder bafs --par "chrX:10001-2781479;chrX:155701383-156030895"
```

`--lengthG 0` is the normal germline setting that worked best on real exomes (single-target CNVs); it does not change the mosaic search. `--par` matters: without it the pseudo-autosomal regions of men look like gains. The mosaic settings themselves need no change; their defaults are the recommended values:

| option | default | meaning |
|---|---|---|
| `--mosaicMinRegions` | 250 | minimum event size in regions (targets for exomes, bins for genomes; 250 kb with 1 kb bins, raise to 1000 for events of 1 Mb and more only) |
| `--mosaicZ` | 5 | evidence needed for an event, in robust standard deviations: against the rest of the sample and against the other samples, for coverage, BAF or both together |
| `--mosaicMaskVariable` | 0.1 | fraction of the most variable regions of the cohort that is ignored |
| `--mosaicMaxChromosomes` | 3 | a sample with events on more chromosomes is flagged `noisy_sample` |
| `--rohMinSNVs` | 50 | minimum number of SNVs of a ROH, and of heterozygous SNVs of a copy-neutral LOH |

To call one sample against the cohort, add `--normalSample Sample1` (all samples are still used as reference, so the BAF files or VCFs of the others are still needed; VCFs of all samples are converted on the first run). Samples that already have an output folder are skipped unless you add `--reanalyseCohort`.

**4. Look at the results.** Every sample folder gets `<sample>_mosaic.tsv`, and with BAFs `<sample>_ROH.tsv`; samples with a confident event also get the IGV track `<sample>_mosaic_cnvs.seg`. A whole-sample picture of copy number and BAF with the events shaded:

```
pip install matplotlib
python3 helper_scripts/plot_mosaic_sample.py --folder outputFolder/normal/Sample1 --sample Sample1 \
    --baf bafs/Sample1.tsv --out Sample1_mosaic.png
```

Always look at the picture before trusting an event: a real mosaic event shows as a step in the copy number over a whole chromosome or arm, and losses and gains also split the heterozygous BAFs into two bands around 0.5. Events of a few percent of the cells (copy number 1.9-2.1) are at the limit; check whether the BAF agrees (`baf_z_sample` and `baf_z_cohort`).

### Output

- `<sample>_mosaic.tsv`: one line per event: region, number of regions, type (`loss`, `gain`, `CN-LOH`), copy number, cell fraction, `z_sample` and `z_cohort` (see below), and with BAFs the number of heterozygous SNVs, the cell fraction estimated from the BAF, the BAF score (log-likelihood ratio of allelic imbalance), `baf_z_sample` and `baf_z_cohort` (the imbalance compared with the same windows in the other samples that have BAF files; empty if fewer than 5 have). `filter` is `PASS`, or `noisy_sample` if more than `--mosaicMaxChromosomes` (default 3) chromosomes carry events: deviations on many chromosomes usually mean a noisy sample, not mosaicism (2-3 chromosomes in blood are often clonal hematopoiesis, e.g. trisomy 12, 20q loss; in cell lines culture aneuploidies are common).
- `<sample>_mosaic_cnvs.seg`: IGV track of the events, written only if there is at least one event and the sample is not noisy (and IGV tracks are on).
- `<sample>_ROH.tsv`: runs of homozygosity (only with a BAF file that contains homozygous SNVs): region, length, number of SNVs and of heterozygous SNVs in it, score, and whether a germline deletion overlaps it (a hemizygous deletion also looks like ROH). The header gives the total ROH length, a quick consanguinity indicator: outbred people from 1000 Genomes have about 10-150 Mb in exomes (many short ROH in regions of low diversity), children of first cousins around 200 Mb, mostly in long segments of several Mb.
- `_cnvs.tsv` gets a header line `##mosaic events: ...`.

### How the events are found

1. Coverage is compared on the square-root scale (as in the normal caller), relative to the median of the sample's autosomes. Regions inside germline calls of a whole copy are masked (germline calls with a smaller change are usually pieces of a mosaic event and are kept), and so are the `--mosaicMaskVariable` (default 10%) most variable regions of the cohort. No extra file of polymorphic regions is needed. Heterozygous SNVs inside masked regions and germline calls are left out too.
2. **Coverage and BAF are segmented together, with ClinCNV's own segmentation** (the same recursive algorithm as for germline CNVs, on a matrix of -2 log-likelihoods with one row per region and one column per state). The states are normal and loss, gain or copy-neutral LOH in a fraction f of the cells, f = 10-100% in steps of 5% (smaller fractions are not reliable and are not reported). A region's value in a state is its coverage log-likelihood (expected copy number 2 - f, 2 + f or 2, with the region's noise in this sample, as in the germline caller) plus the BAF log-likelihood of the heterozygous SNVs in it (expected BAF 1/(2 - f), (1 + f)/(2 + f) or (1 + f)/2, as a mixture around each SNV's centre). An event that is weak in each signal can so be found from both. Without BAFs only the coverage is used.
3. Each segment spanning at least `--mosaicMinRegions` regions is then tested against the sample's own noise and against the cohort:
   - coverage: `z_sample` (mean compared with blocks of the same size elsewhere in this sample, which captures the sample's waves and noise) and `z_cohort` (compared with the same regions in the other samples; chrX and chrY with samples of the same sex; use `--par`);
   - BAF: `baf_z_sample` (imbalance compared with blocks of as many heterozygous SNVs elsewhere in this sample) and `baf_z_cohort` (compared with the same windows in the other samples that have BAF files).
   The coverage evidence is the smaller of its two z-scores (0 if they point in different directions), the BAF evidence the smaller of its two. A **loss or gain** is reported if the coverage evidence is at least `--mosaicZ` (default 5), or if both are at least 2 and together ((coverage + BAF) / sqrt(2)) at least `--mosaicZ`. A **copy-neutral LOH** is reported if the BAF evidence alone is at least `--mosaicZ`, with at least `--rohMinSNVs` heterozygous SNVs and no coverage change (coverage evidence below 2). A loss or gain must correspond to at most about one copy.
4. Real BAFs are not as clean as simulated ones: some SNVs are biased towards the reference allele, and in segmental duplications, HLA or (in cell lines) immunoglobulin loci the BAFs look imbalanced in every sample. So every SNV gets the centre and spread it has in the other samples, SNVs closer than 250 bp count once (the deepest one; they come from the same DNA fragments, and dense clusters of SNVs are mostly paralogous sequence), SNVs in masked regions are left out, the evidence of a single SNV is capped (a few extreme SNVs cannot make an event), and every BAF signal is compared with the sample itself and with the cohort, as above. `baf_z_cohort` needs BAF files of at least 5 other samples; with fewer, only `baf_z_sample` is used.
5. ROH are stretches of homozygous SNVs, found with the same segmentation on a matrix of SNVs with two states (normal: a SNV is heterozygous as often as in the rest of the sample; ROH: heterozygous only by genotyping error), with at least `--rohMinSNVs` SNVs; a ROH never spans more than 3 Mb without SNVs (centromeres).

The former mosaic mode of ClinCNV 1.x (fractional copy-number states 1.1-2.9 in the germline caller itself) has been removed.

## Analysis of germline CNVs in Whole Exome Sequencing using Agilent SureSelect v6 and v7 panels and read depth 100-140

We have validated a script for the annotation of CNVs, namely - how probable is that this particular CNV is a False Positive. It is located in [`helper_scripts/FDR_annotation`](../helper_scripts/FDR_annotation). An example run is:

`Rscript germlineCallsAnnotatorFDR.R --pathToClassifier /helper_scripts/FDR_annotation/randomForests.RObj --input your_clinCNV_file_with_CNVs.tsv --output annotated_file_with_cnvs.tsv`

It will add a column with FDR. FDR of 0.01 means that this CNV has only 1% chance to be a False Positive. 0.9 - it has 90% chance to be False Positive, however, if you see that this CNV is affecting a gene that may be responsible for the disease, that means this CNV deserves a second look, even if it has high chances to be a False Discovery.

All CNVs are evaluated as they are singletons (happen once per studies cohort) - it is possible to achieve higher power for recurrent CNVs, however, usually pathogenic CNVs are rare.
 


# How to interpret results

Your output files will be saved in `/your/folder/normal` directory - `ClinCNV` will make a separate folder per sample and put resulting files there. 

There (unless you specified `--visulizationIGV`, which skips them) you can find 2 [IGV tracks](http://software.broadinstitute.org/software/igv/SEG) - one for real coverage values, second for CNVs track. Both tracks heights denote the underlying copy number (height = 0 denote homozygous deletion, height = 1 denote heterozygous deletion, height = 2 = diploid, height = 3 heterozyous duplication, etc.). Height is cut at level 6 since othervise differences would be much less illustrative (so, even if you have values with copy-number >6, they will be depicted just by points at height 6). You can just drag and drop these tracks into your [IGV browser](http://software.broadinstitute.org/software/igv/home).

**Coverage values** are GC-normalised and median-normalised (that means that "average" coverage for cohort is centered around copy-number 2 in autosomes). But coverage is not square root normalised as it is inside `ClinCNV`'s algorithm - so sometimes even if it seems that the dot is closer to alternative copy-number it may not be true since variances are different for different copy numbers.

**CNV-segments** here are mainly used for algorithmic diagnostic purposes - if the segments are too fragmented or if you clearly see some CNVs in non-polymorphic (variance is usually overestimated for regions that are affected by CNVs frequently) regions that were not detected by ClinCNV, then you've chosen quality threshold as too small/big, respectively, and you need to increase it and re-do the analysis. CNVs are described much more informatively in files "sampleName_cnvs.tsv"

![IGV tracks for one sample (exome seq)][IGV_track]



You can scroll into your data at chromosome level:


![IGV tracks for one sample (exome seq)][IGV_track_chr]

Or deeper at a single event level:

![IGV tracks for one sample (exome seq)][IGV_track_cnv]

## "sampleName_cnvs.tsv" files

You will get tab delimited files with 2 header lines (starting with hashtag), results' table column names and the results table itself.

![Table with results][table_of_results]

The first 3 lines are technical. 4th line shows the inferred gender, 5th line - how many interations of quality score increasing passed since the number of CNVs in the sample became acceptable, quality used is the quality score used, was outlier in clustering? - shows if this sample was an outlier after batch effect clustering.

The last line -- fraction of outliers -- shows how many coverage data points had p-value less than 0.05. It can not really be used for the QC control since having large aneuploidy will lead to high fraction of outliers.

### Columns in the table

`#chr	start	end` - are self explainable - they contain coordinates of detected variants.

`CN_change` denotes a copy number of detected variant. 

`loglikelihood` actually says "how more probable is the detected copy number of the particular region comparing to the baseline (diploid or 1 copy for sex chromosomes in males)?". You can find more detailed description on [wikipedia](https://en.wikipedia.org/wiki/Bayes_factor#Interpretation) (use the second table). According to the table, loglikelihood > 10 means that the strength of evidence in favor of alternative copy number is "Very strong", however, we would recommend you to keep the values even higher (40 or at least 20) - genomic coverage is affected by numerous events such as short indels causing alignment problems, batch effects, sequencing depth, technical artifacts, etc., and the genome is quite long so seeing large loglikelihood changes is not so rare there.

`no_of_regions` shows how many datapoints are included into the variant. Longer variants usually are more credible (but not always, e.g., long variants with small `loglikelihood` value are likely to be false positives).

`length_KB` is just difference between `end` and `start` of the variant.

`potential_AF` shows, how often coverage in particular regions is unusually lower/higher (in case when the variant is deletion/duplication respectively).

`genes` is filled with information only if you used annotated `.bed` file. We recommend to annotate only on-target `.bed` files from the panel since you are mainly interested in ploidy of genes you've included into your panel. If you don't annotate your `.bed` file - you will see just zeros in this column.

`qvalue` is basically p-value from Z-test, corrected for multiple test correction. High p-values are expected to be in polymorphic short regions.


[polymorph_call]: ./images/polymorphic.png "Polymorphic CNV region"
[IGV_track]: images/germline_tracks.png "IGV tracks for germline sample"
[IGV_track_chr]: images/germline_tracks_chrom_level.png "IGV tracks for germline sample (chromosome level)"
[IGV_track_cnv]: images/germline_tracks_cnv_level.png "IGV tracks for germline sample (one CNV level)"
[table_of_results]: ./images/normal_calling.png "Table with results (simulated data)"