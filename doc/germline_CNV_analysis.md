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

`--mosaicism` adds a search for **large** events present in only a fraction of the cells: one-copy losses and gains (copy number between 1 and 3, e.g. 2.3 = a gain in 30% of the cells), and, with BAF files, copy-neutral LOH in a fraction of the cells and runs of homozygosity (ROH). It runs after the normal germline calling of every sample and only reports: the germline calls and `_cnvs.tsv` stay exactly as without the flag, apart from one more header line. Whole-copy changes and high copy numbers remain the job of the normal caller.

Output per sample (in its folder):

- `<sample>_mosaic.tsv`: one line per event: region, number of regions, type (`loss`, `gain`, `CN-LOH`), copy number, cell fraction, `z_sample` and `z_cohort` (see below), and with BAFs the number of heterozygous SNVs, the cell fraction estimated from the BAF, the BAF score (log-likelihood ratio of allelic imbalance) and `baf_z_cohort` (the imbalance compared with the same windows in the other samples that have BAF files). `filter` is `PASS`, or `noisy_sample` if more than `--mosaicMaxChromosomes` (default 3) chromosomes carry events: deviations on many chromosomes usually mean a noisy sample, not mosaicism (2-3 chromosomes in blood are often clonal hematopoiesis, e.g. trisomy 12, 20q loss; in cell lines culture aneuploidies are common).
- `<sample>_mosaic_cnvs.seg`: IGV track of the events, written only if there is at least one event and the sample is not noisy (and IGV tracks are on).
- `<sample>_ROH.tsv`: runs of homozygosity (only with a BAF file that contains homozygous SNVs): region, length, number of SNVs and of heterozygous SNVs in it, score, and whether a germline deletion overlaps it (a hemizygous deletion also looks like ROH). The header gives the total ROH length, a quick consanguinity indicator.
- `_cnvs.tsv` gets a header line `##mosaic events: ...`.

How the events are found:

1. Coverage is compared on the square-root scale (as in the normal caller), relative to the median of the sample's autosomes. Regions inside germline calls of a whole copy are masked (germline calls with a smaller change are usually pieces of a mosaic event and are kept), and so are the `--mosaicMaskVariable` (default 10%) most variable regions of the cohort. No extra file of polymorphic regions is needed.
2. The remaining regions are merged into windows of `--mosaicMinRegions` / 10 regions, every chromosome is segmented (optimal partitioning, one penalty per segment), and the borders are refined to single regions.
3. A segment spanning at least `--mosaicMinRegions` regions (default 250, on-target regions for exomes, bins for genomes) is reported if its mean is at least `--mosaicZ` (default 5) robust standard deviations away (a) from means of blocks of the same size elsewhere in this sample (`z_sample`: this captures the sample's own noise, including waves) and (b) from the same regions in the other samples of the cohort (`z_cohort`: region-specific noise), in the same direction, and corresponds to at most about one copy. chrX and chrY are compared with samples of the same sex (expected copy number 1 in males outside the PAR; use `--par`).
4. With a BAF file, the cell fraction is also estimated from the allelic imbalance of the heterozygous SNVs, and the heterozygous SNVs are scanned for long stretches of allelic imbalance without a coverage change: mosaic copy-neutral LOH (at least `--rohMinSNVs` heterozygous SNVs). Real BAFs are not as clean as simulated ones: some SNVs are biased towards the reference allele, and in segmental duplications, HLA or (in cell lines) immunoglobulin loci the BAFs of all samples look imbalanced. So the BAF files of the whole cohort are used as a reference: every SNV gets the centre and spread it has in the other samples, and a copy-neutral LOH candidate must also be at least `--mosaicZ` robust standard deviations more imbalanced than the same windows in the other samples (`baf_z_cohort`; this check needs BAF files of at least 5 other samples, so give BAF files or VCFs for the whole cohort). ROH are stretches of homozygous SNVs, found as maximal scoring segments (homozygous SNV +, heterozygous SNV -) with at least `--rohMinSNVs` (default 50) SNVs.

BAF files: put `<sample>.tsv` (see [BAF extraction](baf_extraction.md)) or the sample's germline VCF into `--bafFolder`. If the BAF file is missing, ClinCNV creates it from the VCF (`<sample>.vcf.gz` and similar names) with all genotypes, which ROH detection needs. Without BAFs only mosaic losses and gains are reported.

Sensitivity on simulated exome-like data (40 samples, 58,000 regions, systematic noise; `helper_scripts/simulate_cohorts.py --mosaic-samples --roh-samples --germline-bafs`, compared with `helper_scripts/compare_mosaic.py`): events of 250+ regions in 20% or more of the cells and all simulated copy-neutral LOH in 20% or more were found; 10% events only partly; ROH of 50+ SNVs were found; no false events in the clean cohort nor in a cohort with batches and noisy, wavy and low-depth outliers. `helper_scripts/plot_mosaic_sample.py` draws a whole-sample view (copy number and BAF) with the events shaded.

Run time: the extra step is small. A single exome sample (1000 Genomes, 200-sample cohort, 1 thread) took 254 s with `--mosaicism` and 260 s without (the mosaic step itself takes about 2 s). A single genome sample against 199 genomes (chr1-5, X, Y, 1 kb bins, 1 thread) took 24.1 min instead of 23.4 min (+3%) and peak memory rose from 17.3 to 17.8 GB.

Options: `--mosaicMinRegions` [250], `--mosaicMaskVariable` [0.1], `--mosaicZ` [5], `--mosaicMaxChromosomes` [3], `--rohMinSNVs` [50].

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