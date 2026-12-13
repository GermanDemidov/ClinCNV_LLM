# Likelihoods of three baselines after calling: is the median coverage level 1/1, 2/1 or 2/2?
#
# The final calls cut the autosomal arms into segments (called CNAs and the stretches between them). For each
# hypothesis h (baseline haplotype copies A0/B0 = 1/1, 2/1 or 2/2), each purity P of the baseline tumor cells
# and each set of clones, every segment gets its best allele-specific state: a clone of cell fraction f with
# haplotype copies a/b, P - f tumor cells at A0/B0 and 1 - P normal cells at 1/1:
#   coverage ratio  (f (a + b) + (A0 + B0) (P - f) + 2 (1 - P)) / ((A0 + B0) P + 2 (1 - P))
#   allele dosages  f a + A0 (P - f) + (1 - P)   and   f b + B0 (P - f) + (1 - P)
# Score (-2 log-likelihood units, as everywhere in ClinCNV) = coverage + BAF deviance of the segments
#   + priors: --scoreS per CNA segment (state other than the baseline; the score a call has to reach),
#     --penaltyUnusualCN for two-event states, --penaltyHigherCopy per copy above baseline + 1,
#     --clonePenalty per clone other than the baseline tumor cells.
# Segments built from thousands of targets would make any difference look certain, so the coverage of a
# segment gets an extra systematic error (baselineModelCoverageError on the square-root scale) and the BAF
# depths are shrunk by an overdispersion (baselineModelBafOverdispersion).
# 1/1 and 2/2 give exactly the same coverage and BAF for some clone structures (a tetraploid cell is two
# diploid "half cells"), so between them only the priors (number of CNAs and clones) decide.
baselineModelCoverageError = 0.02
baselineModelBafOverdispersion = 0.01
baselineModelMinTargets = 5
baselineHypotheses = list("1/1"=c(1,1), "2/1"=c(2,1), "2/2"=c(2,2))

baselineModelSegments <- function(bed, calls, leftBorders, rightBorders, endsOfChroms) {
  segmentOfTarget = rep(NA, nrow(bed))
  nextId = 1
  for (l in 1:length(leftBorders)) {
    chrom = names(leftBorders)[l]
    if (chrom %in% c("chrX", "chrY", "chrXP")) next
    for (k in 1:2) {
      if (k == 1) {
        rows = which(bed[,1] == chrom & as.numeric(bed[,3]) <= as.numeric(leftBorders[[l]]))
      } else {
        rows = which(bed[,1] == chrom & as.numeric(bed[,2]) >= as.numeric(rightBorders[[l]]))
      }
      if (length(rows) == 0) next
      rows = rows[order(as.numeric(bed[rows,2]))]
      label = rep(0, length(rows))
      if (!is.null(calls) && nrow(calls) > 0) {
        callsChrom = which(calls$chr == chrom)
        for (cl in callsChrom) {
          inside = which(as.numeric(bed[rows,2]) >= calls$start[cl] & as.numeric(bed[rows,3]) <= calls$end[cl])
          label[inside] = cl
        }
      }
      runs = cumsum(c(1, diff(label) != 0))
      segmentOfTarget[rows] = runs + nextId - 1
      nextId = nextId + max(runs)
    }
  }
  segmentOfTarget
}

# Per segment: mean coverage (square-root scale), its error, and the summed BAF deviance on a grid of
# expected higher-allele fractions 0.5..1 (step 0.01)
baselineModelSummaries <- function(coverage, sds, bed, segmentOfTarget, bafTable, propHomHigh, propHomLow, refShift) {
  ids = sort(unique(na.omit(segmentOfTarget)))
  n = as.numeric(table(factor(segmentOfTarget, levels=ids)))
  keep = ids[n >= baselineModelMinTargets]
  bafGrid = seq(0.5, 1, by=0.01)
  bafDeviance = matrix(0, nrow=length(keep), ncol=length(bafGrid))
  segMean = c(); segError = c(); segTargets = c(); segLength = c(); segChr = c(); segStart = c(); segEnd = c()
  for (i in seq_along(keep)) {
    rows = which(segmentOfTarget == keep[i])
    segMean[i] = mean(coverage[rows])
    segError[i] = sqrt(mean(sds[rows]^2) / length(rows) + baselineModelCoverageError^2)
    segTargets[i] = length(rows)
    segLength[i] = max(as.numeric(bed[rows,3])) - min(as.numeric(bed[rows,2]))
    segChr[i] = bed[rows[1],1]; segStart[i] = min(as.numeric(bed[rows,2])); segEnd[i] = max(as.numeric(bed[rows,3]))
    if (!is.null(bafTable)) {
      snvs = which(bafTable[,1] == bed[rows[1],1] & bafTable[,2] >= min(as.numeric(bed[rows,2])) & bafTable[,2] <= max(as.numeric(bed[rows,3])))
      if (length(snvs) > 0) {
        depth = bafTable[snvs,6]; freq = bafTable[snvs,5]
        depthEff = depth / (1 + (depth - 1) * baselineModelBafOverdispersion)
        alt = round(freq * depthEff); depthEff = round(depthEff)
        homHigh = dbinom(alt, depthEff, 0.99); homLow = dbinom(alt, depthEff, 0.01)
        for (g in seq_along(bafGrid)) {
          high = min(0.99, refShift * 2 * bafGrid[g]); low = max(0.01, refShift * 2 * (1 - bafGrid[g]))
          het = 0.5 * dbinom(alt, depthEff, high) + 0.5 * dbinom(alt, depthEff, low)
          prob = propHomHigh * homHigh + propHomLow * homLow + (1 - propHomHigh - propHomLow) * het
          bafDeviance[i, g] = -2 * sum(log(pmax(prob, 10**-50)))
        }
      }
    }
  }
  list(ids=keep, chr=segChr, start=segStart, end=segEnd, mean=segMean, error=segError, targets=segTargets, length=segLength, baf=bafDeviance, bafGrid=bafGrid)
}

baselineModelHypothesis <- function(seg, baseline, purityGrid, cloneGrid, penalties) {
  A0 = baseline[1]; B0 = baseline[2]
  states = expand.grid(a=0:8, b=0:5)
  if (A0 == B0) states = states[states$a >= states$b, ]
  states = states[!(states$a == A0 & states$b == B0), ]
  hiS = pmax(states$a, states$b); loS = pmin(states$a, states$b)
  total = states$a + states$b
  unusual = (states$a != A0) & (states$b != B0) & !(total == 0) & !(states$a == 2 * A0 & states$b == 2 * B0)
  # single LOH-type events of a balanced baseline (2/0 from 1/1, 4/0 from 2/2) are one event
  if (A0 == B0) unusual = unusual & !(hiS == 2 * A0 & loS == 0)
  statePrior = penalties$event + penalties$unusual * unusual + penalties$higherCopy * pmax(0, total - (A0 + B0 + 1))
  best = list(score=Inf)
  for (P in purityGrid) {
    baselineCN = (A0 + B0) * P + 2 * (1 - P)
    fractions = c(P, cloneGrid[cloneGrid < P - 10**-6])
    # deviance of each segment for each clone fraction (best state), and of the baseline state
    cov0 = ((seg$mean - 1) / seg$error)^2
    baf0 = seg$baf[, round((max(A0, B0) * P + (1 - P)) / baselineCN * 100) - 49]
    devBaseline = cov0 + baf0
    devClone = matrix(Inf, nrow=length(seg$mean), ncol=length(fractions))
    for (j in seq_along(fractions)) {
      f = fractions[j]
      cn = (f * total + (A0 + B0) * (P - f) + 2 * (1 - P)) / baselineCN
      dA = f * states$a + A0 * (P - f) + (1 - P); dB = f * states$b + B0 * (P - f) + (1 - P)
      highFraction = ifelse(dA + dB > 0, pmax(dA, dB) / (dA + dB), 0.5)
      gridIndex = round(highFraction * 100) - 49
      devCov = outer(seg$mean, sqrt(cn), "-")^2 / seg$error^2
      devBaf = seg$baf[, gridIndex, drop=F]
      dev = devCov + devBaf + rep(statePrior, each=length(seg$mean))
      devClone[,j] = apply(dev, 1, min)
    }
    # clone sets: main clone P, plus up to two subclones
    mainOnly = pmin(devBaseline, devClone[,1])
    candidates = list(list(score=sum(mainOnly), clones=P))
    if (length(fractions) > 1) {
      for (j in 2:length(fractions)) {
        withOne = pmin(mainOnly, devClone[,j])
        candidates[[length(candidates) + 1]] = list(score=sum(withOne) + penalties$clone, clones=c(P, fractions[j]))
        if (j < length(fractions)) {
          for (j2 in (j + 1):length(fractions)) {
            candidates[[length(candidates) + 1]] = list(score=sum(pmin(withOne, devClone[,j2])) + 2 * penalties$clone, clones=c(P, fractions[j], fractions[j2]))
          }
        }
      }
    }
    scores = sapply(candidates, function(x) x$score)
    if (min(scores) < best$score) {
      best = candidates[[which.min(scores)]]
      best$purity = P
      chosen = match(best$clones, fractions)
      best$baselineSegments = devBaseline <= apply(devClone[, chosen, drop=F], 1, min)
    }
  }
  best
}

# Somatic SNVs (tumor-normal): VAF mixture of the hypothesis' peaks, fitted by EM on SNVs of baseline segments.
# Peaks: clonal SNVs on m of the baseline copies, m = 1..max(A0, B0), at m P / C (C: average copy number,
# (A0 + B0) P + 2 (1 - P)); SNVs of each subclone f at f / C; a neutral tail (density 1/v^2) below P / C;
# uniform noise. Each peak costs log(number of SNVs) (BIC), so extra peaks have to earn their place.
# Note that 1/1 with a clone at exactly half of the main clone has the same peaks as 2/2 (see wgdEvidence.R).
baselineModelSnvDeviance <- function(snvs, baseline, P, clones) {
  if (is.null(snvs) || nrow(snvs) < 20) return(0)
  C = (baseline[1] + baseline[2]) * P + 2 * (1 - P)
  peaks = unique(round(c((1:max(baseline)) * P / C, clones[clones < P - 10**-6] / C), 4))
  peaks = peaks[peaks > 0.02 & peaks < 0.99]
  alt = round(snvs$freq * snvs$depth); depth = snvs$depth
  densities = sapply(peaks, function(v) dbinom(alt, depth, v))
  if (is.null(dim(densities))) densities = matrix(densities, ncol=length(peaks))
  grid = seq(0.03, max(0.031, P / C), length.out=40)
  tailWeights = 1 / grid^2; tailWeights = tailWeights / sum(tailWeights)
  tail = sapply(grid, function(v) dbinom(alt, depth, v)) %*% tailWeights
  noise = 1 / (depth + 1)
  components = cbind(densities, tail, noise)
  weights = rep(1 / ncol(components), ncol(components))
  for (iteration in 1:50) {
    weighted = sweep(components, 2, weights, "*")
    resp = weighted / pmax(rowSums(weighted), 10**-300)
    weights = pmax(colMeans(resp), 10**-6); weights = weights / sum(weights)
  }
  -2 * sum(log(pmax(as.vector(components %*% weights), 10**-300))) + length(peaks) * log(nrow(snvs))
}

# One "##Baseline likelihoods" header line
baselineModelLine <- function(coverage, sds, bed, calls, bafTable, leftBorders, rightBorders, endsOfChroms,
                              propHomHigh, propHomLow, refShift, penalties, currentBaseline="1/1", snvs=NULL) {
  segmentOfTarget = baselineModelSegments(bed, calls, leftBorders, rightBorders, endsOfChroms)
  seg = baselineModelSummaries(coverage, sds, bed, segmentOfTarget, bafTable, propHomHigh, propHomLow, refShift)
  if (length(seg$mean) < 3) return("##Baseline likelihoods: NA (too few segments)")
  purityGrid = seq(0.2, 1, by=0.025)
  cloneGrid = seq(0.1, 0.95, by=0.05)
  results = lapply(baselineHypotheses, function(h) baselineModelHypothesis(seg, h, purityGrid, cloneGrid, penalties))
  snvText = ""
  if (!is.null(snvs) && nrow(snvs) > 0) {
    snvs = snvs[which(!is.na(snvs$freq) & snvs$depth >= 20 & !snvs$chr %in% c("chrX", "chrY")), ]
    segmentOfSnv = rep(NA, nrow(snvs))
    for (i in seq_along(seg$ids)) {
      inside = which(snvs$chr == seg$chr[i] & snvs$start >= seg$start[i] & snvs$start <= seg$end[i])
      segmentOfSnv[inside] = i
    }
    snvDeviance = sapply(names(results), function(h) {
      x = results[[h]]
      useful = snvs[which(!is.na(segmentOfSnv) & x$baselineSegments[pmax(1, segmentOfSnv)]), ]
      baselineModelSnvDeviance(useful, baselineHypotheses[[h]], x$purity, x$clones)
    })
    for (h in names(results)) results[[h]]$score = unname(results[[h]]$score + snvDeviance[h])
    snvText = paste0(", ", nrow(snvs), " somatic SNVs (SNV part: ", paste(paste0(names(snvDeviance), " ", round(snvDeviance - min(snvDeviance), 1)), collapse=", "), ")")
  }
  scores = sapply(results, function(x) x$score)
  delta = scores - min(scores)
  weights = exp(-0.5 * delta); weights = weights / sum(weights)
  parts = sapply(names(results), function(h) paste0(h, ": ", round(delta[h], 1), " (P(baseline) ", format(signif(weights[h], 2), scientific=T), ", purity ", results[[h]]$purity,
                                                    ifelse(length(results[[h]]$clones) > 1, paste0(", subclones ", paste(results[[h]]$clones[-1], collapse=" ")), ""), ")"))
  best = names(scores)[which.min(scores)]
  line = paste0("##Baseline likelihoods (median coverage level as 1/1, 2/1 or 2/2; -2 log-likelihood above the best, ", length(seg$mean), " segments", snvText, ", run baseline ", currentBaseline, "): ",
                paste(parts, collapse="; "), "; best: ", best)
  if (best != currentBaseline & delta[currentBaseline] >= penalties$event) {
    if (setequal(c(best, currentBaseline), c("1/1", "2/2"))) {
      # coverage and BAF can not tell them apart (see wgdEvidence.R): only priors and somatic SNVs decide
      line = paste0(line, "; 1/1 and 2/2 differ here only by priors and somatic SNVs, see ##WGD evidence before rerunning")
    } else {
      flag = c("1/1"="the default diploid model", "2/1"="--triploid", "2/2"="--WGD")[best]
      line = paste0(line, "; the ", best, " baseline fits better, consider rerunning with ", flag)
    }
  }
  line
}
