# Installation of `ClinCNV`

`ClinCNV` is a set of `R` scripts and runs on Linux and macOS. Get the code with

```
git clone https://github.com/GermanDemidov/ClinCNV_LLM.git
```

## R and packages

ClinCNV 2.0.0 needs R 4.0 or newer and is tested with R 4.3. Open `R` and install the packages:

```
install.packages(c("optparse", "robustbase", "MASS", "data.table", "foreach", "doParallel",
                   "mclust", "R.utils", "RColorBrewer", "party", "dbscan", "umap"))
```

`Rcpp` is optional but recommended. With it, somatic calling and the likelihood computations run in C++ and are several times faster. It needs a C++ compiler (for example `build-essential` on Debian/Ubuntu or the Xcode command line tools on macOS). If Rcpp is missing or compiling fails, ClinCNV prints a message and uses the R code, with the same results.

```
install.packages("Rcpp")
```

On Debian or Ubuntu most packages are also available as `r-cran-*` system packages (for example `apt install r-cran-optparse r-cran-data.table ...`).

## Test run

The `samples` folder holds 50 germline exome samples. The run takes about 2.5 minutes on one thread and about 1.2 minutes with 4 threads:

```
fold=/folder/with/the/cloned/ClinCNV_LLM
mkdir $fold/results
Rscript $fold/clinCNV.R --bed $fold/samples/bed_file.bed --normal $fold/samples/coverages_normal.cov \
  --out $fold/results --folderWithScript $fold --numberOfThreads 4
```

Use absolute paths. If the run can not write its results, check the permissions of the output folder.

## Parallel execution

`--numberOfThreads N` uses N parallel workers: germline samples are called in parallel, one process per sample, and the slowest cohort-wide steps (noise per region, neighbour correlations) are spread over the workers. Parallel and sequential runs give identical results. Parallel workers need process forking, so on Windows, or when workers can not be started for another reason, ClinCNV says so and runs sequentially.

Tumor-normal pairs are called one after the other. To use more cores for a large somatic cohort, split the pairs file and start one ClinCNV process per part, each with its own copy of the BAF folder (ClinCNV writes into it).

## Memory

Memory grows with the size of the coverage table (regions x samples x 8 bytes). A simulated cohort of 30 genomes in 1 kb windows (3.1 million regions, a table of 0.7 GB) needs 4.3 GB with one thread. With 150 such genomes, `--noPlot` and `R_GC_MEM_GROW=0` it needs 11.5 GB and 26 minutes to call one sample. If memory is tight:

- Use `--numberOfThreads 1`. With more threads, every sample that is called at the same time needs memory of its own, about 3 GB for 3.1 million regions (the 30 genomes need 12.8 GB with 3 threads).
- Set `R_GC_MEM_GROW=0` in front of the command (`R_GC_MEM_GROW=0 Rscript clinCNV.R ...`). R then frees unused memory more eagerly, at the price of a slightly slower run (3.6 GB for the 30 genomes).

## Tools for preparing the input

For preparing the input files we recommend [`ngs-bits`](https://github.com/imgag/ngs-bits), which is easiest to install with [`bioconda`](https://github.com/imgag/ngs-bits/blob/master/doc/install_bioconda.md). Continue with [preliminary_steps.md](preliminary_steps.md).
