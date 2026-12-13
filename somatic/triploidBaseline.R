# Triploid (2/1) baseline for tumor-only calling: the --triploid flag and the "##Triploid evidence" line.
#
# Without --triploid the median coverage level of the chromosome arms is the 1/1 baseline (unless BAF-balanced
# arms move it down). In a near-triploid tumor that level is often 2/1: then the heterozygous SNPs of these
# arms are split to (1 + P) / (2 + P) and 1 / (2 + P) instead of 0.5 (P: purity of the 2/1 cells), i.e.
# |BAF - 0.5| = P / (2 (2 + P)), 1/6 at purity 1.
#
# Check (tested on 99 CCLE cell lines against ABSOLUTE ploidy): arms at the median level (+-0.15 log2), at
# least half of them imbalanced (median |BAF - 0.5| > 0.1) and their median |BAF - 0.5| between 0.13 and 0.21
# (0.21 keeps LOH-dominated hypodiploid tumors out). Purity has to be high (about 0.7 or more) for the check
# to fire at all; at low purity a 2/1 level is not told apart from a 1/1 level with subclonal imbalance.
triploidLevelTolerance = 0.15
triploidImbalancedDev = 0.1
triploidDevRange = c(0.13, 0.21)
triploidMinArmTargets = 50

# per autosomal arm: median log2 coverage (log2Coverage relative to the baseline) and median |BAF - 0.5| of
# heterozygous-looking SNPs (0.1 < BAF < 0.9, depth >= 30)
triploidBaselineCheck <- function(bafTable, log2Coverage, bed, leftBorders, rightBorders, endsOfChroms) {
  freqs = as.numeric(bafTable[,5])
  depths = as.numeric(bafTable[,6])
  armCov = c(); armDev = c()
  for (l in 1:length(leftBorders)) {
    chrom = names(leftBorders)[l]
    if (chrom %in% c("chrX", "chrY", "chrXP")) next
    for (k in 1:2) {
      if (k == 1) {
        rowsBed = which(bed[,1] == chrom & as.numeric(bed[,3]) <= as.numeric(leftBorders[[l]]))
        rowsBaf = which(bafTable[,1] == chrom & as.numeric(bafTable[,2]) <= as.numeric(leftBorders[[l]]))
      } else {
        rowsBed = which(bed[,1] == chrom & as.numeric(bed[,2]) >= as.numeric(rightBorders[[l]]))
        rowsBaf = which(bafTable[,1] == chrom & as.numeric(bafTable[,2]) >= as.numeric(rightBorders[[l]]))
      }
      if (length(rowsBed) < triploidMinArmTargets) next
      het = rowsBaf[which(depths[rowsBaf] >= 30 & freqs[rowsBaf] > 0.1 & freqs[rowsBaf] < 0.9)]
      if (length(het) <= 20) next
      armCov = c(armCov, median(log2Coverage[rowsBed], na.rm=T))
      armDev = c(armDev, median(abs(freqs[het] - 0.5)))
    }
  }
  atLevel = which(abs(armCov) <= triploidLevelTolerance)
  result = list(arms=length(armCov), levelArms=length(atLevel), imbalanced=NA, dev=NA, fires=F, purity=NA)
  if (length(atLevel) < 3) return(result)
  result$imbalanced = mean(armDev[atLevel] > triploidImbalancedDev)
  result$dev = median(armDev[atLevel])
  result$fires = result$imbalanced >= 0.5 & result$dev >= triploidDevRange[1] & result$dev <= triploidDevRange[2]
  # |BAF - 0.5| = P / (2 (2 + P))  ->  P = 4 d / (1 - 2 d)
  result$purity = min(1, max(0, 4 * result$dev / (1 - 2 * result$dev)))
  result
}

# States of the tumor-only model with a 2/1 default. Cells: a clone of cell fraction f with haplotype copies
# hapA/hapB (hapA: the haplotype with 2 copies in the baseline), P - f tumor cells at 2/1, 1 - P normal 1/1.
# Coverage (diploid units, 2 = baseline level): 2 (f (hapA + hapB) + 3 (P - f) + 2 (1 - P)) / (2 + P).
# Expected allele dosages for the BAF: hapA: f hapA + 2 (P - f) + (1 - P); hapB: f hapB + (P - f) + (1 - P).
# The first two states are the defaults of autosomes (2/1) and of male chrX/chrY.
triploidStates <- function(purityGrid, P, bafGiven) {
  cn = c(2, 1); major = c(2, 1); minor = c(1, 0); hapA = c(2, 1); hapB = c(1, 0); pur = c(0, 0)
  pairs = expand.grid(hapA=0:10, hapB=0:10)
  pairs = pairs[pmin(pairs$hapA, pairs$hapB) <= 3, ]
  pairs = pairs[!(pmax(pairs$hapA, pairs$hapB) == 2 & pmin(pairs$hapA, pairs$hapB) == 1), ]   # 2/1 and its swap
  pairs = pairs[!(pmin(pairs$hapA, pairs$hapB) == 0 & pmax(pairs$hapA, pairs$hapB) > 6), ]
  for (f in purityGrid[purityGrid <= P + 10**-6]) {
    for (i in 1:nrow(pairs)) {
      a = pairs$hapA[i]; b = pairs$hapB[i]
      if (a == 0 & b == 0 & f >= 0.8 & !bafGiven) next
      cn = c(cn, 2 * (f * (a + b) + 3 * (P - f) + 2 * (1 - P)) / (2 + P))
      major = c(major, max(a, b)); minor = c(minor, min(a, b))
      hapA = c(hapA, a); hapB = c(hapB, b); pur = c(pur, f)
    }
  }
  list(cn=cn, major=major, minor=minor, hapA=hapA, hapB=hapB, purity=pur)
}

triploidAlleleDosages <- function(hapA, hapB, f, P) {
  list(A = f * hapA + 2 * (P - f) + (1 - P), B = f * hapB + (P - f) + (1 - P))
}

# two independent events from 2/1: both haplotypes changed, except the single events 0/0 and 4/2 (duplication)
triploidUnusualStates <- function(hapA, hapB) {
  (hapA != 2) & (hapB != 1) & !(hapA == 0 & hapB == 0) & !(hapA == 4 & hapB == 2)
}

triploidEvidenceLine <- function(check, baselineMoved, triploidMode, P) {
  if (is.null(check)) return("##Triploid evidence: NA (no BAF file)")
  parts = paste0("arms at the median coverage level: ", check$levelArms, " of ", check$arms)
  if (!is.na(check$dev)) {
    parts = paste0(parts, "; imbalanced (|BAF - 0.5| > ", triploidImbalancedDev, "): ", round(check$imbalanced, 2),
                   "; median |BAF - 0.5|: ", round(check$dev, 3), " (", triploidDevRange[1], "-", triploidDevRange[2], " with >= 0.5 imbalanced hints at a 2/1 baseline)")
  }
  if (triploidMode) {
    return(paste0("##Triploid evidence (baseline 2/1, run with --triploid): ", parts, "; purity of the 2/1 cells used: ", round(P, 3)))
  }
  line = paste0("##Triploid evidence (baseline 1/1): ", parts)
  if (baselineMoved) {
    line = paste0(line, "; baseline was moved to a lower BAF-balanced level, so the median level is not the baseline")
  } else if (check$fires) {
    line = paste0(line, "; a triploid (2/1) baseline is suspected, try to rerun with --triploid flag!")
  }
  line
}

# Tumor-normal state table with a 2/1 default (columns as datasetOfPuritiesCopies in somaticSolver.R, plus the
# haplotype copies hapA, hapB): state (coverage in diploid units), major/minor copy number, expected allele
# dosages for the BAF, purity (cell fraction of the clone), second-event columns (unused here).
triploidStatesTN <- function(purityGrid, P, maxCN) {
  st = triploidStates(purityGrid, P, TRUE)
  keep = which((st$hapA + st$hapB) <= maxCN)
  keep = keep[keep > 2]
  dos = triploidAlleleDosages(st$hapA[keep], st$hapB[keep], st$purity[keep], P)
  body = cbind(pmax(st$cn[keep], 0.0001), st$major[keep], st$minor[keep], dos$A, dos$B, st$purity[keep], 1, 1, 0, st$hapA[keep], st$hapB[keep])
  body = body[order(body[,1]), , drop=F]
  defaults = rbind(c(2, 2, 1, 1 + P, 1, 0, 1, 1, 0, 2, 1), c(1, 1, 0, 1, 0, 0, 1, 1, 0, 1, 0))
  result = rbind(defaults, body)
  colnames(result) = c("state", "major_cn", "minor_cn", "major_BAF", "minor_BAF", "purity", "major_cn_second", "minor_cn_second", "purity_second", "hapA", "hapB")
  result
}
