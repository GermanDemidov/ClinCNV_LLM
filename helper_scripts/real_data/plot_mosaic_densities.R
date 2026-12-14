# Benchmarking helper (not part of ClinCNV). For every mosaic call of a sample: two densities side
# by side, (1) BAF of the heterozygous SNVs and (2) copy number of the regions (ClinCNV _cov.seg),
# inside the call (coloured: loss red, gain blue, copy-neutral LOH orange) vs. a reference (grey,
# transparent): the rest of the same chromosome, or the sample's other autosomes when the rest of
# the chromosome is short or covered by other calls of the sample. Bandwidth: Sheather-Jones
# (bw.SJ, sensitive to small peaks); BAFs (counts / depth) are spread by +-0.5 read / depth first,
# otherwise bw.SJ collapses on the lattice of fractions.
# usage: Rscript plot_mosaic_densities.R <BAF .tsv or -> <ClinCNV sample folder> <sample> <out folder> [minDepth=20]
args = commandArgs(trailingOnly = TRUE)
bafFile = args[1]; folder = args[2]; sample = args[3]; outFolder = args[4]
minDepth = if (length(args) >= 5) as.numeric(args[5]) else 20
readTable = function(f) { l = readLines(f); l = sub("^#chr", "chr", l[!startsWith(l, "##")]); read.table(text = l, sep = "\t", header = TRUE, stringsAsFactors = FALSE) }
calls = readTable(file.path(folder, paste0(sample, "_mosaic.tsv")))
if (nrow(calls) == 0) quit(save = "no")
covLines = readLines(file.path(folder, paste0(sample, "_cov.seg")))
cov = read.table(text = covLines[!startsWith(covLines, "#")], sep = "\t", header = TRUE, stringsAsFactors = FALSE)
cov = cov[is.finite(cov$value),]
het = NULL
if (bafFile != "-" && file.exists(bafFile)) {
  baf = read.table(bafFile, sep = "\t", stringsAsFactors = FALSE)[,c(1,2,5,6)]
  colnames(baf) = c("chr", "pos", "baf", "depth")
  if (!any(startsWith(baf$chr, "chr"))) baf$chr = paste0("chr", baf$chr)
  het = baf[baf$baf >= 0.1 & baf$baf <= 0.9 & baf$depth >= minDepth,]
  set.seed(1)
  het$baf = het$baf + runif(nrow(het), -0.5, 0.5) / het$depth
}
colourOf = function(type) if (type == "gain") "blue" else if (type == "loss") "red" else "darkorange"
grey = adjustcolor("grey40", 0.35)
dens = function(x, from, to) density(x, bw = tryCatch(max(bw.SJ(x), (to - from) / 500), error = function(e) bw.nrd0(x)), from = from, to = to)
panel = function(xIn, xOut, from, to, xlab, col, labelOut, expected = c()) {
  if (length(xIn) < 10 || length(xOut) < 10) { plot.new(); title(xlab = xlab); text(0.5, 0.5, "too few values"); return(invisible()) }
  dIn = dens(xIn, from, to); dOut = dens(xOut, from, to)
  plot(dOut, col = grey, lwd = 6, main = "", xlab = xlab, ylim = c(0, max(dIn$y, dOut$y) * 1.08))
  lines(dIn, col = col, lwd = 2)
  abline(v = expected, lty = 3, col = "grey50")
  legend("topright", c(paste0("inside (", length(xIn), ")"), paste0(labelOut, " (", length(xOut), ")")), col = c(col, grey), lwd = c(2, 6), bty = "n", cex = 0.75)
}
dir.create(outFolder, showWarnings = FALSE, recursive = TRUE)
autosomes = function(chr) !chr %in% c("chrX", "chrY")
for (i in seq_len(nrow(calls))) {
  cl = calls[i,]; col = colourOf(cl$type)
  inCov = cov$chr == cl$chr & cov$start >= cl$start & cov$end <= cl$end
  otherCalls = calls[-i,,drop = FALSE]; otherCalls = otherCalls[otherCalls$chr == cl$chr,,drop = FALSE]
  coveredByOthers = function(chr, pos) { r = rep(FALSE, length(pos)); for (j in seq_len(nrow(otherCalls))) r = r | (pos >= otherCalls$start[j] & pos <= otherCalls$end[j]); r }
  restCov = cov$chr == cl$chr & !inCov & !coveredByOthers(cov$chr, cov$start)
  useRest = sum(restCov) >= max(50, 0.2 * sum(inCov))
  outCov = if (useRest) restCov else autosomes(cov$chr) & cov$chr != cl$chr
  labelOut = if (useRest) "rest of chromosome" else "other autosomes"
  f = cl$cell_fraction
  png(file.path(outFolder, paste0(sample, "_", cl$chr, "_", cl$start, "_densities.png")), width = 2000, height = 760, res = 200)
  par(mfrow = c(1, 2), mar = c(4, 4, 1, 1), oma = c(0, 0, 2, 0))
  if (!is.null(het)) {
    inB = het$chr == cl$chr & het$pos >= cl$start & het$pos <= cl$end
    outB = if (useRest) het$chr == cl$chr & !inB & !coveredByOthers(het$chr, het$pos) else autosomes(het$chr) & het$chr != cl$chr
    expected = if (cl$type == "loss") c(1 / (2 - f), 1 - 1 / (2 - f)) else if (cl$type == "gain") c((1 + f) / (2 + f), 1 - (1 + f) / (2 + f)) else c((1 + f) / 2, (1 - f) / 2)
    panel(het$baf[inB], het$baf[outB], 0.1, 0.9, "BAF of heterozygous SNVs", col, labelOut, expected)
  } else { plot.new(); text(0.5, 0.5, "no BAF file") }
  panel(pmin(cov$value[inCov], 4), pmin(cov$value[outCov], 4), 0, 4, "copy number of the regions", col, labelOut, cl$copy_number)
  mtext(paste0(sample, " ", cl$chr, ":", round(cl$start / 1e6, 1), "-", round(cl$end / 1e6, 1), " Mb, ", cl$type, " in ", round(100 * f), "% of cells"), outer = TRUE, cex = 1, font = 2)
  dev.off()
}
