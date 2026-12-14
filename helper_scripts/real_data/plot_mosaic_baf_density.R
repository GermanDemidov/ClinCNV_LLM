# Benchmarking helper (not part of ClinCNV). Density of the heterozygous BAFs inside a mosaic event vs. outside it on the same chromosome
# (bandwidth: Sheather-Jones, bw.SJ, sensitive to small peaks; a mosaic loss, gain or copy-neutral
# LOH splits the single peak at 0.5 into two peaks at 0.5 +- delta).
# For an event covering the whole chromosome, "outside" is all other autosomes.
# usage: Rscript plot_mosaic_baf_density.R <sample.tsv BAF file> <sample_mosaic.tsv> <out folder> [minDepth=20]
args = commandArgs(trailingOnly = TRUE)
bafFile = args[1]; mosaicFile = args[2]; outFolder = args[3]
minDepth = if (length(args) >= 4) as.numeric(args[4]) else 20
baf = read.table(bafFile, sep = "\t", stringsAsFactors = FALSE)[,c(1,2,5,6)]
colnames(baf) = c("chr", "pos", "baf", "depth")
if (!any(startsWith(baf$chr, "chr"))) baf$chr = paste0("chr", baf$chr)
het = baf[baf$baf >= 0.1 & baf$baf <= 0.9 & baf$depth >= minDepth,]
lines = readLines(mosaicFile)
lines = sub("^#chr", "chr", lines[!startsWith(lines, "##")])
calls = read.table(text = lines, sep = "\t", header = TRUE, stringsAsFactors = FALSE)
sample = sub("_mosaic.tsv$", "", basename(mosaicFile))
dir.create(outFolder, showWarnings = FALSE, recursive = TRUE)
for (i in seq_len(nrow(calls))) {
  cl = calls[i,]
  inside = het$chr == cl$chr & het$pos >= cl$start & het$pos <= cl$end
  outside = het$chr == cl$chr & !inside
  outsideLabel = "rest of the chromosome"
  if (sum(outside) < 50) { outside = !het$chr %in% c(cl$chr, "chrX", "chrY"); outsideLabel = "other autosomes" }
  if (sum(inside) < 20) next
  dIn = density(het$baf[inside], bw = bw.SJ(het$baf[inside]), from = 0.1, to = 0.9)
  dOut = density(het$baf[outside], bw = bw.SJ(het$baf[outside]), from = 0.1, to = 0.9)
  png(file.path(outFolder, paste0(sample, "_", cl$chr, "_", cl$start, "_baf_density.png")), width = 1400, height = 900, res = 200)
  plot(dOut, col = adjustcolor("grey40", 0.45), lwd = 6, main = paste0(sample, " ", cl$chr, ":", round(cl$start / 1e6, 1), "-", round(cl$end / 1e6, 1), " Mb, ", cl$type, " in ", round(100 * cl$cell_fraction), "% of cells"),
       xlab = "BAF of heterozygous SNVs", ylim = c(0, max(dIn$y, dOut$y) * 1.05), cex.main = 0.9)
  lines(dIn, col = ifelse(cl$type == "gain", "blue", ifelse(cl$type == "loss", "red", "darkorange")), lwd = 2)
  abline(v = 0.5, lty = 3, col = "grey60")
  legend("topright", c(paste0("inside the event (", sum(inside), " SNVs)"), paste0(outsideLabel, " (", sum(outside), " SNVs)")),
         col = c(ifelse(cl$type == "gain", "blue", ifelse(cl$type == "loss", "red", "darkorange")), adjustcolor("grey40", 0.45)), lwd = c(2, 6), bty = "n", cex = 0.8)
  dev.off()
}
