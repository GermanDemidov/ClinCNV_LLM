# Likelihoods of the baseline after calling: is the run's baseline level 1/1, 2/1 or 2/2 (and, when the run moved
# its baseline below the median level, is the median level 2/1)?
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
baselineModelCoverageError = 0.01
baselineModelBafOverdispersion = 0.01
baselineModelMinTargets = 5
baselineHypotheses = list("1/1"=c(1,1), "2/1"=c(2,1), "2/2"=c(2,2))
# When the run moved its baseline down to a lower allele-balanced level (tumor-only and tumor-normal default
# runs do so), the three readings above are of that moved level. A near-triploid tumor then often fits "moved
# level = 1/1" well, although --triploid (median level = 2/1) is the better model: on CCLE cell lines the
# moved-baseline runs kept a ploidy of 2.2-2.6 where karyotypes and other tools say about 3. So a fourth
# reading, "2/1 at median", reads the median coverage level (medianLevel on the run's square-root scale) as
# 2/1: coverage and its error are divided by medianLevel, which is the same as a 2/1 baseline at that level.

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

baselineModelStates <- function(baseline, penalties) {
  A0 = baseline[1]; B0 = baseline[2]
  states = expand.grid(a=0:8, b=0:5)
  if (A0 == B0) states = states[states$a >= states$b, ]
  states = states[!(states$a == A0 & states$b == B0), ]
  hiS = pmax(states$a, states$b); loS = pmin(states$a, states$b)
  total = states$a + states$b
  unusual = (states$a != A0) & (states$b != B0) & !(total == 0) & !(states$a == 2 * A0 & states$b == 2 * B0)
  # single LOH-type events of a balanced baseline (2/0 from 1/1, 4/0 from 2/2) are one event
  if (A0 == B0) unusual = unusual & !(hiS == 2 * A0 & loS == 0)
  states$prior = penalties$event + penalties$unusual * unusual + penalties$higherCopy * pmax(0, total - (A0 + B0 + 1))
  states
}

# deviance of every segment in the baseline state and, per clone fraction, its best state (and which one)
baselineModelSegmentFits <- function(seg, baseline, states, P, fractions) {
  A0 = baseline[1]; B0 = baseline[2]
  total = states$a + states$b
  baselineCN = (A0 + B0) * P + 2 * (1 - P)
  devBaseline = ((seg$mean - 1) / seg$error)^2 + seg$baf[, round((max(A0, B0) * P + (1 - P)) / baselineCN * 100) - 49]
  devClone = matrix(Inf, nrow=length(seg$mean), ncol=length(fractions))
  stateClone = matrix(NA, nrow=length(seg$mean), ncol=length(fractions))
  for (j in seq_along(fractions)) {
    f = fractions[j]
    cn = (f * total + (A0 + B0) * (P - f) + 2 * (1 - P)) / baselineCN
    dA = f * states$a + A0 * (P - f) + (1 - P); dB = f * states$b + B0 * (P - f) + (1 - P)
    highFraction = ifelse(dA + dB > 0, pmax(dA, dB) / (dA + dB), 0.5)
    dev = outer(seg$mean, sqrt(cn), "-")^2 / seg$error^2 + seg$baf[, round(highFraction * 100) - 49, drop=F] + rep(states$prior, each=length(seg$mean))
    stateClone[,j] = max.col(-dev, ties.method="first")
    devClone[,j] = dev[cbind(seq_len(nrow(dev)), stateClone[,j])]
  }
  list(devBaseline=devBaseline, devClone=devClone, stateClone=stateClone)
}

# Best purity and clone sets of one baseline reading by coverage and BAF: the baselineModelTopK best
# (purity, clones) candidates, each with the state of every segment (a, b, cell fraction; NA = baseline)
baselineModelTopK = 10
baselineModelHalfCloneTolerance = 0.075
baselineModelHypothesis <- function(seg, baseline, purityGrid, cloneGrid, penalties) {
  states = baselineModelStates(baseline, penalties)
  candidates = list()
  for (P in purityGrid) {
    fractions = c(P, cloneGrid[cloneGrid < P - 10**-6])
    fits = baselineModelSegmentFits(seg, baseline, states, P, fractions)
    mainOnly = pmin(fits$devBaseline, fits$devClone[,1])
    sets = list(1)
    if (length(fractions) > 1) {
      for (j in 2:length(fractions)) {
        sets[[length(sets) + 1]] = c(1, j)
        if (j < length(fractions)) for (j2 in (j + 1):length(fractions)) sets[[length(sets) + 1]] = c(1, j, j2)
      }
    }
    # 1/1 reading: a subclone at half of the main clone is what a WGD looks like (a tetraploid cell = two
    # diploid half cells), so a diploid reading has to pay for that coincidence
    halfClonePenalty = function(set) {
      if (baseline[1] + baseline[2] != 2 || length(set) < 2) return(0)
      ifelse(any(abs(fractions[set[-1]] - P / 2) <= baselineModelHalfCloneTolerance), penalties$halfClone, 0)
    }
    scores = sapply(sets, function(set) sum(pmin(fits$devBaseline, apply(fits$devClone[, set, drop=F], 1, min))) + penalties$clone * (length(set) - 1) + halfClonePenalty(set))
    for (k in order(scores)[1:min(baselineModelTopK, length(scores))]) {
      set = sets[[k]]
      devs = fits$devClone[, set, drop=F]
      which = max.col(-devs, ties.method="first")
      isBaseline = fits$devBaseline <= devs[cbind(seq_along(which), which)]
      stateIndex = fits$stateClone[, set, drop=F][cbind(seq_along(which), which)]
      candidates[[length(candidates) + 1]] = list(score=scores[k], purity=P, clones=fractions[set],
        a=ifelse(isBaseline, NA, states$a[stateIndex]), b=ifelse(isBaseline, NA, states$b[stateIndex]),
        f=ifelse(isBaseline, NA, fractions[set][which]))
    }
  }
  candidates[order(sapply(candidates, function(x) x$score))[1:min(baselineModelTopK, length(candidates))]]
}

# Somatic SNVs (tumor-normal) for one candidate (purity P, clones, state of every segment). Every SNV gets
# the VAF peaks its segment allows, at a fraction of the segment's average copy number C (all cells):
#   clonal (all tumor cells): m P / C for each multiplicity m = 1..max(copies of one haplotype) of the
#     baseline (baseline and subclonal-CNA segments) or of the clonal CNA state (clonal CNA segments);
#   subclonal: g / C for each subclone g (one copy).
# The clonal component is the AVERAGE of its peaks (all multiplicities equally likely a priori), so a reading
# with more peaks pays for them unless the SNVs really sit there (Occam factor); a neutral tail (1/v^2 below
# P / C) and uniform noise complete the mixture, whose 4 weights are fitted by EM. In a 2/2 tumor the
# post-WGD SNVs sit at P / C (m = 1) and the pre-WGD ones at 2 P / C (m = 2); a 1/1 reading of the same
# tumor can only put the first peak there through a subclone at half of the main clone, which costs
# --clonePenalty in the coverage/BAF part (see wgdEvidence.R for why coverage and BAF can not tell).
baselineModelSnvDeviance <- function(snvs, segmentOfSnv, baseline, candidate) {
  use = which(!is.na(segmentOfSnv))
  if (is.null(snvs) || length(use) < 20) return(0)
  snvs = snvs[use, ]; segment = segmentOfSnv[use]
  A0 = baseline[1]; B0 = baseline[2]; P = candidate$purity
  subclones = candidate$clones[candidate$clones < P - 10**-6]
  a = candidate$a[segment]; b = candidate$b[segment]; f = candidate$f[segment]
  isBaseline = is.na(a)
  C = ifelse(isBaseline, (A0 + B0) * P + 2 * (1 - P), f * (a + b) + (A0 + B0) * (P - f) + 2 * (1 - P))
  maxM = ifelse(!isBaseline & abs(f - P) < 10**-6, pmax(a, b), max(A0, B0))
  alt = round(snvs$freq * snvs$depth); depth = snvs$depth
  clonal = rep(0, length(alt))
  for (m in 1:max(1, max(maxM))) {
    ok = maxM >= m
    clonal[ok] = clonal[ok] + dbinom(alt[ok], depth[ok], pmin(0.99, m * P / C[ok])) / maxM[ok]
  }
  sub = rep(0, length(alt))
  for (g in subclones) sub = sub + dbinom(alt, depth, pmin(0.99, g / C)) / length(subclones)
  grid = seq(0.05, 1, length.out=30)
  tail = rep(0, length(alt))
  for (v in grid) tail = tail + dbinom(alt, depth, pmin(0.99, v * P / C)) / v^2
  tail = tail / sum(1 / grid^2)
  noise = 1 / (depth + 1)
  components = cbind(clonal, sub, tail, noise)
  if (length(subclones) == 0) components = components[, -2, drop=F]
  weights = rep(1 / ncol(components), ncol(components))
  for (iteration in 1:100) {
    weighted = sweep(components, 2, weights, "*")
    resp = weighted / pmax(rowSums(weighted), 10**-300)
    weights = pmax(colMeans(resp), 10**-6); weights = weights / sum(weights)
  }
  -2 * sum(log(pmax(as.vector(components %*% weights), 10**-300)))
}

# One "##Baseline likelihoods" header line
baselineModelLine <- function(coverage, sds, bed, calls, bafTable, leftBorders, rightBorders, endsOfChroms,
                              propHomHigh, propHomLow, refShift, penalties, currentBaseline="1/1", snvs=NULL, medianLevel=1) {
  segmentOfTarget = baselineModelSegments(bed, calls, leftBorders, rightBorders, endsOfChroms)
  seg = baselineModelSummaries(coverage, sds, bed, segmentOfTarget, bafTable, propHomHigh, propHomLow, refShift)
  if (length(seg$mean) < 3) return("##Baseline likelihoods: NA (too few segments)")
  purityGrid = seq(0.2, 1, by=0.025)
  cloneGrid = seq(0.1, 0.95, by=0.05)
  # coarse purity grid, then a fine one (step 0.005) around the best coarse purity of each reading: a grid
  # step of 0.025 already costs more than the priors between readings when there are many segments
  fitReading = function(segUsed, h) {
    coarse = baselineModelHypothesis(segUsed, h, purityGrid, cloneGrid, penalties)
    fineGrid = seq(max(0.2, coarse[[1]]$purity - 0.025), min(1, coarse[[1]]$purity + 0.025), by=0.005)
    both = c(coarse, baselineModelHypothesis(segUsed, h, fineGrid, cloneGrid, penalties))
    both[order(sapply(both, function(x) x$score))[1:min(baselineModelTopK, length(both))]]
  }
  hypotheses = baselineHypotheses
  candidates = lapply(hypotheses, function(h) fitReading(seg, h))
  if (!is.na(medianLevel) && abs(medianLevel - 1) > 0.01) {
    segMedian = seg
    segMedian$mean = seg$mean / medianLevel
    segMedian$error = seg$error / medianLevel
    candidates[["2/1 at median"]] = fitReading(segMedian, c(2,1))
    hypotheses[["2/1 at median"]] = c(2,1)
  }
  snvText = ""
  segmentOfSnv = NULL
  if (!is.null(snvs) && nrow(snvs) > 0) {
    snvs = snvs[which(!is.na(snvs$freq) & snvs$depth >= 20 & !snvs$chr %in% c("chrX", "chrY")), ]
    segmentOfSnv = rep(NA, nrow(snvs))
    for (i in seq_along(seg$ids)) {
      segmentOfSnv[which(snvs$chr == seg$chr[i] & snvs$start >= seg$start[i] & snvs$start <= seg$end[i])] = i
    }
    if (sum(!is.na(segmentOfSnv)) < 20) segmentOfSnv = NULL
  }
  # SNVs choose among the best coverage/BAF candidates of each reading (purity and clones)
  results = list(); snvPart = c()
  for (h in names(candidates)) {
    totals = sapply(candidates[[h]], function(x) x$score + ifelse(is.null(segmentOfSnv), 0, baselineModelSnvDeviance(snvs, segmentOfSnv, hypotheses[[h]], x)))
    results[[h]] = candidates[[h]][[which.min(totals)]]
    results[[h]]$score = min(totals)
    snvPart[h] = min(totals) - candidates[[h]][[which.min(totals)]]$score
  }
  if (!is.null(segmentOfSnv)) {
    snvText = paste0(", ", sum(!is.na(segmentOfSnv)), " somatic SNVs (SNV part: ", paste(paste0(names(snvPart), " ", round(snvPart - min(snvPart), 1)), collapse=", "), ")")
  }
  scores = sapply(results, function(x) x$score)
  delta = scores - min(scores)
  weights = exp(-0.5 * delta); weights = weights / sum(weights)
  parts = sapply(names(results), function(h) paste0(h, ": ", round(delta[h], 1), " (P(baseline) ", format(signif(weights[h], 2), scientific=T), ", purity ", results[[h]]$purity,
                                                    ifelse(length(results[[h]]$clones) > 1, paste0(", subclones ", paste(results[[h]]$clones[-1], collapse=" ")), ""), ")"))
  best = names(scores)[which.min(scores)]
  movedText = ifelse("2/1 at median" %in% names(results), paste0("; the run moved its baseline below the median coverage level (median level ", round(medianLevel^2, 3), " x baseline coverage), '2/1 at median' reads the median level as 2/1 as --triploid does"), "")
  line = paste0("##Baseline likelihoods (the run's baseline level as 1/1, 2/1 or 2/2", movedText, "; -2 log-likelihood above the best, ", length(seg$mean), " segments", snvText, ", run baseline ", currentBaseline, "): ",
                paste(parts, collapse="; "), "; best: ", best)
  if (best != currentBaseline & delta[currentBaseline] >= penalties$event) {
    if (setequal(c(best, currentBaseline), c("1/1", "2/2"))) {
      # coverage and BAF can not tell them apart (see wgdEvidence.R): only priors and somatic SNVs decide
      line = paste0(line, "; 1/1 and 2/2 differ here only by priors and somatic SNVs, see ##WGD evidence before rerunning")
    } else {
      flag = c("1/1"="the default diploid model", "2/1"="--triploid", "2/2"="--WGD", "2/1 at median"="--triploid")[best]
      line = paste0(line, "; the ", best, " baseline fits better, consider rerunning with ", flag)
    }
  }
  line
}
