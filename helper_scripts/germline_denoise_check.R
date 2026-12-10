# Quick check, without running ClinCNV, of what the germline --denoise (robust PCA) does to a germline
# cohort from simulate_cohorts.py, simulated twice with the same seed: once with systematic noise
# (--germline-noise-factors) and once without.
#
#   Rscript helper_scripts/germline_denoise_check.R <sim_noisy> <sim_clean> <out_dir> [strengths]
#
# strengths: comma-separated --denoise values (default 0.25,0.5,0.75,1,1.25,1.5,2).
# Coverage is normalised roughly as ClinCNV does (sample median, then the per-region median of the
# cohort; autosomes only) and denoised with denoise_input_matrix, the function clinCNV.R calls.
# Writes into out_dir:
#   noise.tsv    per sample and run: MAD of the log2 ratio outside germline CNVs
#   signal.tsv   per germline CNV and run: median log2 ratio inside the CNV, and the noise-free value
#   lfc_<run>.tsv.gz  log2 ratios (targets x samples) for helper_scripts/germline_denoise_plots.py

suppressMessages({library(robustbase); library(data.table); library(MASS)})
args = commandArgs(trailingOnly = TRUE)
simNoisy = args[1]; simClean = args[2]; outDir = args[3]
strengths = if (length(args) > 3) as.numeric(strsplit(args[4], ",")[[1]]) else c(0.25, 0.5, 0.75, 1, 1.25, 1.5, 2)
thisFile = sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
Rcpp_global = FALSE
suppressMessages(source(file.path(dirname(thisFile), "..", "generalHelpers.R")))
dir.create(outDir, showWarnings = FALSE, recursive = TRUE)

prepare = function(sim, keep = NULL) {
  d = fread(file.path(sim, "germline/normal.cov"))
  bed = as.data.frame(d[, 1:3]); m = as.matrix(d[, -(1:3)])
  autosomes = !bed[, 1] %in% c("chrX", "chrY")
  m = m[autosomes, ]; bed = bed[autosomes, ]
  m = sweep(m, 2, apply(m, 2, median), "/")
  med = apply(m, 1, median)
  if (is.null(keep)) keep = med > 0.3
  list(cov = sweep(m[keep, ], 1, med[keep], "/"), bed = bed[keep, ], keep = keep)
}
noisy = prepare(simNoisy); clean = prepare(simClean, noisy$keep)
bed = noisy$bed
samples = read.table(file.path(simNoisy, "germline/truth_samples.tsv"), header = T, sep = "\t")
gender = samples$sex[match(colnames(noisy$cov), samples$sample)]
truth = read.table(file.path(simNoisy, "germline/truth_cnvs.tsv"), header = T, sep = "\t")
truth = truth[!truth$chr %in% c("chrX", "chrY"), ]

inCnv = matrix(FALSE, nrow(bed), ncol(noisy$cov), dimnames = list(NULL, colnames(noisy$cov)))
cnvIdx = lapply(seq_len(nrow(truth)), function(i) {
  idx = which(bed[, 1] == truth$chr[i] & bed[, 2] >= truth$start[i] - 1 & bed[, 3] <= truth$end[i])
  inCnv[idx, truth$sample[i]] <<- TRUE
  idx
})

lfc = function(cov) log2(pmax(cov, 1e-3))
runs = list("noise-free" = lfc(clean$cov), "noisy" = lfc(noisy$cov))
for (s in strengths)
  runs[[paste0("noisy, --denoise ", s)]] = lfc(suppressMessages(denoise_input_matrix(bed, noisy$cov, gender, s)))
ref = runs[["noise-free"]]

noise = list(); signal = list()
for (r in names(runs)) {
  X = runs[[r]]
  mad = sapply(seq_len(ncol(X)), function(j) { y = X[!inCnv[, j], j]; 1.4826 * median(abs(y - median(y))) })
  noise[[r]] = data.frame(run = r, sample = colnames(X), mad = round(mad, 4))
  med = sapply(seq_len(nrow(truth)), function(i) median(X[cnvIdx[[i]], truth$sample[i]]))
  refmed = sapply(seq_len(nrow(truth)), function(i) median(ref[cnvIdx[[i]], truth$sample[i]]))
  signal[[r]] = data.frame(run = r, sample = truth$sample, chr = truth$chr, start = truth$start,
                           n_targets = truth$n_targets, state = paste0(truth$major_cn, "/", truth$minor_cn),
                           ref = round(refmed, 4), val = round(med, 4))
  tag = gsub("[^A-Za-z0-9.]+", "_", r)
  fwrite(cbind(bed, round(X, 4)), file.path(outDir, paste0("lfc_", tag, ".tsv.gz")), sep = "\t")
  cat(sprintf("%-22s noise %.3f\n", r, median(mad)))
}
fwrite(do.call(rbind, noise), file.path(outDir, "noise.tsv"), sep = "\t")
fwrite(do.call(rbind, signal), file.path(outDir, "signal.tsv"), sep = "\t")
