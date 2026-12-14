# Detection of large mosaic CNVs, mosaic copy-neutral LOH and long runs of homozygosity (ROH)
# in germline samples (--mosaicism). Runs after the normal germline calling of a sample and
# only reports: the germline calls are not changed.
#
# Mosaic CNVs (coverage):
#   * copy-number deviation of every region from its expected copy number (2, or 1 for chrX
#     and chrY of males outside the PAR): 2 * coverage^2 - expected (coverage is the
#     normalised square-root coverage, 1 = 2 copies)
#   * regions inside germline calls and the --mosaicMaskVariable most variable regions of the
#     cohort are masked
#   * the remaining regions are merged into windows of --mosaicMinRegions / 10 regions and
#     every chromosome is segmented (optimal partitioning, one penalty per segment)
#   * a segment with at least --mosaicMinRegions regions is a mosaic call if its deviation is
#     at least --mosaicZ robust standard deviations away from (a) means of blocks of the same
#     size elsewhere in this sample (sample noise, including waves) and (b) the same regions in
#     the other samples of the cohort (region noise), and corresponds to at most one copy
# Mosaic copy-neutral LOH (BAF, if a BAF file is available): the heterozygous SNVs are
# segmented on the squared distance of their BAF from the sample's balanced BAF; a segment is
# a call if its allelic imbalance is significant and its coverage does not change.
# ROH (BAF files with homozygous SNVs, e.g. created from a VCF by ClinCNV): runs of
# homozygous SNVs, found with an X-drop maximal scoring segment search.
# More than --mosaicMaxChromosomes chromosomes with mosaic calls marks the sample as noisy.

mosaicExpectedCopyNumber <- function(bed, gender, parRegions) {
  expected = rep(2, nrow(bed))
  if (gender == "M") {
    onX = bed[,1] == "chrX"
    expected[onX | bed[,1] == "chrY"] = 1
    if (!is.null(parRegions) && nrow(parRegions) > 0) {
      for (i in 1:nrow(parRegions)) {
        inPar = onX & as.numeric(bed[,3]) >= parRegions[i,2] & as.numeric(bed[,2]) <= parRegions[i,3]
        expected[inPar] = NA
      }
    }
  }
  expected
}

parsePARForMosaic <- function(par) {
  if (is.null(par) || par == "NO") return(NULL)
  parts = strsplit(strsplit(par, ";")[[1]], "[:-]")
  data.frame(chrom = sapply(parts, `[`, 1), start = as.numeric(sapply(parts, `[`, 2)),
             end = as.numeric(sapply(parts, `[`, 3)), stringsAsFactors = F)
}

# moves every inner border (start of a segment, positions in x) by up to `range` values to the
# position that separates the levels of its two neighbouring segments best
refineBorders <- function(borders, x, range) {
  if (length(borders) <= 2) return(borders)
  for (j in 2:(length(borders) - 1)) {
    left = borders[j - 1]:(borders[j] - 1); right = borders[j]:(borders[j + 1] - 1)
    levelLeft = mean(x[left]); levelRight = mean(x[right])
    lo = max(borders[j - 1] + 1, borders[j] - range); hi = min(borders[j + 1] - 1, borders[j] + range)
    if (hi <= lo || levelLeft == levelRight) next
    # gain of putting the border at k: sum over [lo, k) of the log-likelihood ratio left vs right
    score = (x[lo:hi] - (levelLeft + levelRight) / 2) * sign(levelLeft - levelRight)
    gains = c(0, cumsum(score))
    borders[j] = lo - 1 + which.max(gains)
  }
  borders
}

spannedRegions <- function(bed, chrom, regions) {
  first = min(as.numeric(bed[regions,2])); last = max(as.numeric(bed[regions,3]))
  sum(bed[,1] == chrom & as.numeric(bed[,2]) >= first & as.numeric(bed[,3]) <= last)
}

# optimal partitioning of x into segments (Gaussian mean model with standard deviation sd),
# penalty per segment, every segment at least minLength values; returns the segment starts
optimalPartitioning <- function(x, sd, penalty, minLength) {
  n = length(x)
  if (n < 2 * minLength) return(1)
  cs = c(0, cumsum(x))
  cs2 = c(0, cumsum(x^2))
  best = c(-penalty, rep(Inf, n))
  lastStart = rep(1L, n)
  for (t in minLength:n) {
    s = 0:(t - minLength)
    s = s[is.finite(best[s + 1])]
    if (length(s) == 0) next
    len = t - s
    cost = (cs2[t + 1] - cs2[s + 1] - (cs[t + 1] - cs[s + 1])^2 / len) / sd^2
    total = best[s + 1] + cost + penalty
    k = which.min(total)
    best[t + 1] = total[k]
    lastStart[t] = s[k] + 1L
  }
  starts = c()
  t = n
  while (t > 0) {
    starts = c(lastStart[t], starts)
    t = lastStart[t] - 1
  }
  starts
}

# weighted means of consecutive groups of `size` values (the last group takes the remainder
# if it has at least half the size, otherwise it joins the previous group)
groupedMeans <- function(values, weights, size) {
  n = length(values)
  groups = (seq_len(n) - 1) %/% size + 1
  nGroups = max(groups)
  if (nGroups > 1 && sum(groups == nGroups) < size / 2) groups[groups == nGroups] = nGroups - 1
  sums = rowsum(values * weights, groups, reorder = T)[,1]
  ws = rowsum(weights, groups, reorder = T)[,1]
  list(means = sums / ws, groups = groups)
}

# location and standard deviation of the mean of k windows in this sample: median and robust sd (Qn) of the means of
# non-overlapping blocks of k windows; for k too large for 20 blocks, extrapolated from the
# largest block size that has 20 blocks (sd ~ 1 / sqrt(k))
blockSd <- function(windowValuesByChrom, k) {
  statsForSize <- function(size) {
    blockMeans = unlist(lapply(windowValuesByChrom, function(v) {
      if (length(v) < size) return(c())
      nb = length(v) %/% size
      colMeans(matrix(v[1:(nb * size)], nrow = size))
    }))
    if (length(blockMeans) < 20) return(NULL)
    c(location = median(blockMeans), sd = Qn(blockMeans))
  }
  stats = statsForSize(k)
  if (!is.null(stats)) return(stats)
  size = k
  while (size > 1) {
    size = max(1, floor(size / 2))
    stats = statsForSize(size)
    if (!is.null(stats)) return(c(location = unname(stats["location"]), sd = unname(stats["sd"]) * sqrt(size / k)))
  }
  c(location = NA, sd = NA)
}

readGermlineBaf <- function(bafFolder, sampleName) {
  if (is.null(bafFolder)) return(NULL)
  fileName = file.path(bafFolder, paste0(sampleName, ".tsv"))
  if (!file.exists(fileName)) return(NULL)
  bafs = tryCatch(data.table::fread(fileName, header = F, sep = "\t", data.table = F, showProgress = F),
                  error = function(e) NULL)
  if (is.null(bafs) || nrow(bafs) == 0 || ncol(bafs) < 6) {
    print(paste("BAF file", fileName, "could not be read, mosaic and ROH detection without BAFs."))
    return(NULL)
  }
  bafs = bafs[,1:6]
  colnames(bafs) = c("chr", "start", "end", "id", "baf", "depth")
  bafs$chr = as.character(bafs$chr)
  if (!any(startsWith(bafs$chr, "chr"))) bafs$chr = paste0("chr", bafs$chr)
  bafs = bafs[is.finite(bafs$baf) & is.finite(bafs$depth) & bafs$depth >= 10,]
  bafs[order(bafs$chr, bafs$start),]
}

# heterozygous SNVs: BAF between 0.1 and 0.9 (a mosaic copy-neutral LOH in 70% of the cells
# still has BAFs of 0.15/0.85), depth at least 10
heterozygousOnly <- function(bafs) {
  bafs[bafs$baf >= 0.1 & bafs$baf <= 0.9 & bafs$depth >= 10,]
}

# per-site reference of the heterozygous SNVs of the cohort (all BAF files of the cohort in the
# BAF folder): number of samples heterozygous at the site, sums of their BAFs, of the squared
# BAFs and of the binomial variances (0.25 / depth).
# Real BAFs are biased towards the reference allele at some sites and much more variable than
# binomial in segmental duplications, HLA, immunoglobulin loci etc.; the reference lets every
# site have its own centre and variance (leave-one-out, so the sample itself is not counted)
buildBafSiteReference <- function(bafFolder, sampleNames, bed = NULL, minRegions = 250) {
  if (is.null(bafFolder)) return(NULL)
  sums = NULL
  nFiles = 0
  for (sampleName in sampleNames) {
    bafs = suppressWarnings(readGermlineBaf(bafFolder, sampleName))
    if (is.null(bafs)) next
    het = heterozygousOnly(bafs)
    if (nrow(het) == 0) next
    nFiles = nFiles + 1
    one = data.table::data.table(chr = het$chr, start = het$start, n = 1, sumBaf = het$baf, sumSq = het$baf^2, sumBinom = 0.25 / het$depth)
    sums = if (is.null(sums)) one else data.table::rbindlist(list(sums, one))
    sums = sums[, list(n = sum(n), sumBaf = sum(sumBaf), sumSq = sum(sumSq), sumBinom = sum(sumBinom)), by = c("chr", "start")]
  }
  if (is.null(sums)) return(NULL)
  data.table::setkeyv(sums, c("chr", "start"))
  print(paste("Reference of heterozygous SNVs from", nFiles, "BAF file(s) of the cohort:", nrow(sums), "sites"))
  reference = list(sites = sums, nFiles = nFiles)
  if (!is.null(bed)) reference = c(reference, bafImbalanceGrid(bafFolder, sampleNames, bed, minRegions, reference))
  reference
}

# fixed grid of windows (minRegions / 10 consecutive regions of the bed file, per chromosome)
mosaicGrid <- function(bed, minRegions) {
  windowSize = max(1, round(minRegions / 10))
  chroms = bed[,1]
  indexInChrom = ave(seq_len(nrow(bed)), chroms, FUN = seq_along)
  as.integer(factor(paste(chroms, (indexInChrom - 1) %/% windowSize), levels = unique(paste(chroms, (indexInChrom - 1) %/% windowSize))))
}

# grid window of every SNV: the window of the last region starting at or before it
gridOfSites <- function(sites, bed, grid) {
  result = rep(NA_integer_, nrow(sites))
  for (chrom in unique(sites$chr)) {
    inBed = which(bed[,1] == chrom)
    if (length(inBed) == 0) next
    inSites = which(sites$chr == chrom)
    position = findInterval(sites$start[inSites], as.numeric(bed[inBed, 2]))
    position[position == 0] = 1
    result[inSites] = grid[inBed[position]]
  }
  result
}

# allelic imbalance of every sample of the cohort in every grid window: sum over the
# heterozygous SNVs of (BAF - centre)^2 - expected variance (its mean estimates delta^2) and the
# number of SNVs. Lets a copy-neutral LOH candidate be compared with the same windows of the
# other samples, as the coverage is: loci with an imbalance in many samples (paralogous
# sequences, HLA, immunoglobulin loci of cell lines) are artefacts, not mosaicism
bafImbalanceGrid <- function(bafFolder, sampleNames, bed, minRegions, siteReference) {
  grid = mosaicGrid(bed, minRegions)
  nGrid = max(grid)
  gridSum = matrix(NA_real_, nrow = nGrid, ncol = length(sampleNames), dimnames = list(NULL, sampleNames))
  gridN = matrix(0L, nrow = nGrid, ncol = length(sampleNames), dimnames = list(NULL, sampleNames))
  for (k in seq_along(sampleNames)) {
    bafs = suppressWarnings(readGermlineBaf(bafFolder, sampleNames[k]))
    if (is.null(bafs)) next
    het = prepareHeterozygousSites(bafs, siteReference)
    if (is.null(het)) next
    g = gridOfSites(het, bed, grid)
    ok = !is.na(g)
    excess = ((het$baf - het$center)^2 - het$var)[ok]
    gridSum[,k] = 0
    sums = tapply(excess, g[ok], sum)
    counts = tapply(excess, g[ok], length)
    gridSum[as.integer(names(sums)), k] = sums
    gridN[as.integer(names(counts)), k] = as.integer(counts)
  }
  list(grid = grid, gridSum = gridSum, gridN = gridN)
}

# imbalance (mean excess, ~delta^2) of a segment in the cohort, as z-score of the sample against
# the other samples with BAFs (NA with fewer than 5 of them)
bafCohortZ <- function(reference, bed, chrom, start, end, sampleName, otherSamples) {
  if (is.null(reference) || is.null(reference$grid)) return(NA)
  regions = which(bed[,1] == chrom & as.numeric(bed[,3]) >= start & as.numeric(bed[,2]) <= end)
  if (length(regions) == 0 || !sampleName %in% colnames(reference$gridSum)) return(NA)
  windows = unique(reference$grid[regions])
  sums = colSums(reference$gridSum[windows,,drop=F])
  counts = colSums(reference$gridN[windows,,drop=F])
  value = sums / pmax(1, counts)
  others = intersect(otherSamples, colnames(reference$gridSum))
  others = others[!is.na(sums[others]) & counts[others] >= 20]
  if (length(others) < 5 || is.na(sums[sampleName])) return(NA)
  # floor of the spread: an imbalance of delta ~ 0.02
  spread = max(Qn(value[others]), 4e-4)
  unname((value[sampleName] - median(value[others])) / spread)
}

# heterozygous SNVs with their expected centre and variance. Without a site reference (or at
# sites heterozygous in fewer than 3 other samples): the sample's median BAF and the binomial
# variance times the sample's overdispersion. With it: the centre and the overdispersion of
# the site in the other samples, shrunk towards the sample's values (3 pseudo-samples)
prepareHeterozygousSites <- function(bafs, siteReference = NULL, minOthers = 3, shrink = 3) {
  het = heterozygousOnly(bafs)
  if (nrow(het) < 100) return(NULL)
  center = median(het$baf)
  binomialVar = center * (1 - center) / het$depth
  ratio = (het$baf - center)^2 / binomialVar
  # chi-square(1) median 0.455
  overdispersion = max(1, median(ratio) / 0.455)
  het$center = center
  het$var = binomialVar * overdispersion
  if (!is.null(siteReference)) {
    ref = siteReference$sites[data.table::data.table(chr = het$chr, start = het$start), on = c("chr", "start")]
    ref$n[is.na(ref$n)] = 0
    # leave the sample itself out
    nOthers = pmax(0, ref$n - 1)
    useRef = nOthers >= minOthers
    n = nOthers[useRef]
    siteCenter = (ref$sumBaf[useRef] - het$baf[useRef]) / n
    siteVar = ((ref$sumSq[useRef] - het$baf[useRef]^2) / n - siteCenter^2) * n / (n - 1)
    siteBinomial = (ref$sumBinom[useRef] - 0.25 / het$depth[useRef]) / n
    siteOverdispersion = pmax(0, siteVar) / siteBinomial
    het$center[useRef] = (nOthers[useRef] * siteCenter + shrink * center) / (nOthers[useRef] + shrink)
    het$var[useRef] = binomialVar[useRef] * pmax(1, (nOthers[useRef] * siteOverdispersion + shrink * overdispersion) / (nOthers[useRef] + shrink))
  }
  het
}

# log-likelihood ratio of allelic imbalance delta (BAF = center +- delta, mixture) vs. balance
bafImbalance <- function(baf, var, center) {
  if (length(baf) < 5) return(c(delta = NA, llr = NA))
  deltas = seq(0, 0.45, by = 0.005)
  ll = sapply(deltas, function(d) {
    sum(log(0.5 * dnorm(baf, center + d, sqrt(var)) + 0.5 * dnorm(baf, center - d, sqrt(var)) + 1e-300))
  })
  k = which.max(ll)
  c(delta = deltas[k], llr = 2 * (ll[k] - ll[1]))
}

# cell fraction from a BAF imbalance delta for a loss, a gain or copy-neutral LOH
cellFractionFromBaf <- function(delta, type) {
  if (is.na(delta)) return(NA)
  if (type == "loss") return(min(1, 4 * delta / (1 + 2 * delta)))
  if (type == "gain") return(min(1, 4 * delta / (1 - 2 * delta)))
  min(1, 2 * delta)
}

# maximal scoring segments of a score sequence with an X-drop: a segment is extended while its
# running sum stays above 0 and above its maximum minus xDrop, and ends at its maximum.
# Returns a matrix with columns start, end, score for segments scoring at least minScore.
maximalScoringSegments <- function(scores, minScore, xDrop) {
  out = matrix(nrow = 0, ncol = 3, dimnames = list(NULL, c("start", "end", "score")))
  n = length(scores)
  start = 1
  while (start <= n) {
    current = 0; best = 0; bestEnd = start - 1
    i = start
    while (i <= n) {
      current = current + scores[i]
      if (current > best) {
        best = current; bestEnd = i
      }
      if (current <= 0 || current < best - xDrop) break
      i = i + 1
    }
    if (bestEnd >= start && best >= minScore) out = rbind(out, c(start, bestEnd, best))
    # continue after the segment (or after the point where the running sum dropped)
    start = if (bestEnd >= start) bestEnd + 1 else i + 1
  }
  out
}

# runs of homozygosity: score +log((1-e)/(1-h)) for a homozygous SNV, log(e/h) for a
# heterozygous one (h: fraction of heterozygous SNVs in the sample, e: genotyping error),
# maximal scoring segments with an X-drop of xDrop
detectROH <- function(bafs, gender, germlineDeletions, minSites, minScore = 30, xDrop = 20, maxGap = 3e6) {
  if (is.null(bafs)) return(NULL)
  chroms = setdiff(unique(bafs$chr), c("chrY", if (gender == "M") "chrX"))
  bafs = bafs[bafs$chr %in% chroms,]
  isHom = bafs$baf < 0.05 | bafs$baf > 0.95
  isHet = bafs$baf >= 0.15 & bafs$baf <= 0.85
  bafs = bafs[isHom | isHet,]
  isHom = isHom[isHom | isHet]
  if (nrow(bafs) < 100 || mean(isHom) < 0.05) {
    print("The BAF file has (almost) no homozygous SNVs, ROH can not be detected (create BAF files with all genotypes, e.g. let ClinCNV create them from the VCF).")
    return(NULL)
  }
  h = min(0.9, max(0.2, mean(!isHom)))
  e = 0.01
  scoreHom = log((1 - e) / (1 - h))
  scoreHet = log(e / h)
  result = list()
  for (chrom in chroms) {
    selChrom = which(bafs$chr == chrom)
    if (length(selChrom) < minSites) next
    # a ROH does not span a gap of more than maxGap without SNVs (centromeres, heterochromatin)
    block = cumsum(c(1, diff(bafs$start[selChrom]) > maxGap))
    for (sel in split(selChrom, block)) {
    if (length(sel) < minSites) next
    scores = ifelse(isHom[sel], scoreHom, scoreHet)
    segments = maximalScoringSegments(scores, minScore, xDrop)
    for (r in seq_len(nrow(segments))) {
      sites = sel[segments[r,1]:segments[r,2]]
      if (length(sites) < minSites) next
      result[[length(result) + 1]] = data.frame(chr = chrom, start = bafs$start[sites[1]], end = bafs$end[sites[length(sites)]],
                                                n_snvs = length(sites), n_het = sum(!isHom[sites]), score = round(segments[r,3], 1),
                                                stringsAsFactors = F)
    }
    }
  }
  if (length(result) == 0) return(data.frame(chr = character(0), start = numeric(0), end = numeric(0), n_snvs = integer(0),
                                             n_het = integer(0), score = numeric(0)))
  roh = do.call(rbind, result)
  roh$length_KB = round((roh$end - roh$start) / 1000, 1)
  roh$overlaps_deletion = "no"
  if (!is.null(germlineDeletions) && nrow(germlineDeletions) > 0) {
    for (i in 1:nrow(roh)) {
      overlap = germlineDeletions[,1] == roh$chr[i] & germlineDeletions[,3] >= roh$start[i] & germlineDeletions[,2] <= roh$end[i]
      if (any(overlap)) roh$overlaps_deletion[i] = "yes"
    }
  }
  roh[,c("chr", "start", "end", "length_KB", "n_snvs", "n_het", "score", "overlaps_deletion")]
}

detectMosaicEvents <- function(coverageNormalised, bed, regionSds, sampleIndex, genders, germlineCalls, bafs,
                               minRegions = 250, maskVariable = 0.1, zThreshold = 5, parRegions = NULL, sampleScales = NULL,
                               bafSiteReference = NULL, minSnvs = 50) {
  gender = genders[sampleIndex]
  windowSize = max(1, round(minRegions / 10))
  minWindows = max(2, floor(minRegions / windowSize))
  expected = mosaicExpectedCopyNumber(bed, gender, parRegions)
  # masks: germline calls, the most variable regions, chrY of females, chrY if it has not been
  # normalised (too few males in the cohort)
  use = !is.na(expected)
  if (gender == "F") use[bed[,1] == "chrY"] = F
  if (sum(genders == "M") <= 2) use[bed[,1] == "chrY"] = F
  if (is.null(sampleScales)) sampleScales = rep(1, ncol(coverageNormalised))
  # deviation on the square-root scale of the coverage (noise roughly constant, means unbiased),
  # relative to the median of the autosomes of each sample; copies = 2 * (deviation + baseline)^2
  baseline = sqrt(expected / 2)
  deviation = coverageNormalised[,sampleIndex] / sampleScales[sampleIndex] - baseline
  # germline calls are masked if their coverage fits a whole copy (deviation of 0.7 copies or
  # more); calls with a smaller deviation are usually pieces of a mosaic event
  if (!is.null(germlineCalls) && nrow(germlineCalls) > 0) {
    for (i in 1:nrow(germlineCalls)) {
      chromOfCall = ifelse(germlineCalls[i,1] == "chrXP", "chrX", germlineCalls[i,1])
      inCall = which(bed[,1] == chromOfCall & as.numeric(bed[,3]) >= as.numeric(germlineCalls[i,2]) & as.numeric(bed[,2]) <= as.numeric(germlineCalls[i,3]))
      if (length(inCall) == 0) next
      copyDeviation = 2 * (median(deviation[inCall], na.rm = T) + median(baseline[inCall], na.rm = T))^2 - median(expected[inCall], na.rm = T)
      if (is.na(copyDeviation) || abs(copyDeviation) >= 0.7 || length(inCall) < 3) use[inCall] = F
    }
  }
  if (maskVariable > 0) {
    variable = regionSds > quantile(regionSds, 1 - maskVariable, names = F)
    use[variable] = F
  }
  weights = 1 / pmax(regionSds, median(regionSds) / 10)^2
  autosomal = !bed[,1] %in% c("chrX", "chrY")

  chroms = unique(bed[use,1])
  windowsByChrom = list()
  for (chrom in chroms) {
    idx = which(use & bed[,1] == chrom)
    if (length(idx) < windowSize) next
    g = groupedMeans(deviation[idx], weights[idx], windowSize)
    windowsByChrom[[chrom]] = list(idx = idx, means = g$means, groups = g$groups)
  }
  autosomalWindows = lapply(windowsByChrom[names(windowsByChrom) %in% bed[autosomal,1]], function(w) w$means)
  allWindowValues = unlist(autosomalWindows)
  if (length(allWindowValues) < 50) {
    print("Too few regions for mosaic detection.")
    return(list(calls = NULL, noiseSd = NA))
  }
  # segmentation noise: spread of the window values (including waves), robust to events in
  # less than half of the genome
  windowSd = max(Qn(allWindowValues), Qn(diff(allWindowValues)) / sqrt(2), 1e-6)
  penalty = 3 * log(length(allWindowValues))

  candidates = list()
  for (chrom in names(windowsByChrom)) {
    w = windowsByChrom[[chrom]]
    if (length(w$means) < minWindows) next
    starts = optimalPartitioning(w$means, windowSd, penalty, max(2, floor(minWindows / 2)))
    # region-level borders (positions in w$idx), refined between neighbouring segments
    borders = c(match(starts, w$groups), length(w$idx) + 1)
    borders = refineBorders(borders, deviation[w$idx], 2 * windowSize)
    for (s in 1:(length(borders) - 1)) {
      regions = w$idx[borders[s]:(borders[s + 1] - 1)]
      # size of the event: all regions it spans, masked ones included
      if (spannedRegions(bed, chrom, regions) < minRegions) next
      candidates[[length(candidates) + 1]] = list(chrom = chrom, regions = regions,
                                                  nWindows = max(1, round(length(regions) / windowSize)))
    }
  }

  calls = list()
  for (cand in candidates) {
    regions = cand$regions
    meanDeviation = sum(deviation[regions] * weights[regions]) / sum(weights[regions])
    own = blockSd(autosomalWindows, cand$nWindows)
    zOwn = (meanDeviation - own["location"]) / own["sd"]
    if (cand$chrom %in% c("chrX", "chrY")) {
      others = setdiff(which(genders == gender), sampleIndex)
    } else {
      others = setdiff(seq_len(ncol(coverageNormalised)), sampleIndex)
    }
    if (length(others) < 5) next
    othersDeviation = colSums((sweep(coverageNormalised[regions, others, drop=F], 2, sampleScales[others], "/") - baseline[regions]) * weights[regions]) / sum(weights[regions])
    sdCohort = Qn(othersDeviation)
    zCohort = (meanDeviation - median(othersDeviation)) / sdCohort
    if (!is.finite(zOwn) || !is.finite(zCohort)) next
    if (abs(zOwn) < zThreshold || abs(zCohort) < zThreshold || sign(zOwn) != sign(zCohort)) next
    # copy number relative to the cohort
    copyChange = copiesFromSqrt(meanDeviation, othersDeviation, baseline[regions[1]])
    fraction = abs(copyChange)
    # one copy at most (a larger change is a germline CNV for the normal caller)
    if (fraction > 1.2) next
    type = ifelse(copyChange < 0, "loss", "gain")
    calls[[length(calls) + 1]] = data.frame(chr = cand$chrom, start = min(as.numeric(bed[regions,2])), end = max(as.numeric(bed[regions,3])),
                                            n_regions = spannedRegions(bed, cand$chrom, regions), type = type,
                                            copy_number = round(expected[regions[1]] + copyChange, 2),
                                            cell_fraction = round(min(1, fraction), 3),
                                            z_sample = round(unname(zOwn), 1), z_cohort = round(zCohort, 1), stringsAsFactors = F)
  }
  calls = if (length(calls) > 0) do.call(rbind, calls) else NULL

  # BAF: support of the coverage calls and copy-neutral LOH
  het = if (!is.null(bafs)) prepareHeterozygousSites(bafs, bafSiteReference) else NULL
  if (!is.null(calls)) {
    calls$baf_snvs = NA; calls$baf_cell_fraction = NA; calls$baf_score = NA; calls$baf_z_cohort = NA
  }
  if (!is.null(het)) {
    if (!is.null(calls)) {
      for (i in 1:nrow(calls)) {
        inCall = het$chr == calls$chr[i] & het$start >= calls$start[i] & het$end <= calls$end[i]
        expectedCopies = ifelse(calls$chr[i] %in% c("chrX", "chrY") & gender == "M", 1, 2)
        if (sum(inCall) >= 5 & expectedCopies == 2) {
          imbalance = bafImbalance(het$baf[inCall], het$var[inCall], het$center[inCall])
          calls$baf_snvs[i] = sum(inCall)
          calls$baf_cell_fraction[i] = round(cellFractionFromBaf(imbalance["delta"], calls$type[i]), 3)
          calls$baf_score[i] = round(imbalance["llr"], 1)
          calls$baf_z_cohort[i] = round(bafCohortZ(bafSiteReference, bed, calls$chr[i], calls$start[i], calls$end[i],
                                                   colnames(coverageNormalised)[sampleIndex], colnames(coverageNormalised)[-sampleIndex]), 1)
        }
      }
    }
    cnloh = detectMosaicCNLOH(het, gender, bed, use, deviation, weights, coverageNormalised, baseline, sampleIndex, genders,
                              autosomalWindows, minRegions, zThreshold, calls, sampleScales, minSnvs, bafSiteReference)
    if (!is.null(cnloh)) calls = if (is.null(calls)) cnloh else rbind(calls, cnloh)
  }
  if (!is.null(calls)) {
    calls = calls[order(match(calls$chr, unique(bed[,1])), calls$start),]
    rownames(calls) = NULL
  }
  list(calls = calls, noiseSd = windowSd, bafsUsed = !is.null(het))
}

# median normalised (square-root) coverage of the autosomes of every sample (1 = 2 copies)
mosaicSampleScales <- function(coverageNormalised, bed) {
  autosomes = which(!bed[,1] %in% c("chrX", "chrY"))
  apply(coverageNormalised[autosomes,,drop=F], 2, median)
}

# copy-number change of a segment from its mean square-root deviation, relative to the median
# of the same regions in the other samples
copiesFromSqrt <- function(meanDeviation, othersDeviation, baseline) {
  2 * (baseline + meanDeviation)^2 - 2 * (baseline + median(othersDeviation))^2
}

# copy-neutral LOH in a fraction of the cells: segments of the heterozygous SNVs (statistic:
# squared distance from the balanced BAF minus its expected variance, mean = delta^2) that are
# long enough (at least minRegions regions of the coverage data), have a significant
# imbalance and no significant coverage change
detectMosaicCNLOH <- function(het, gender, bed, use, deviation, weights, coverageNormalised, baseline, sampleIndex, genders,
                              autosomalWindows, minRegions, zThreshold, coverageCalls, sampleScales, minSnvs = 50,
                              bafSiteReference = NULL) {
  het = het[!het$chr %in% c("chrY", if (gender == "M") "chrX"),]
  if (nrow(het) < 100) return(NULL)
  # SNVs per window: as many as the regions of a coverage window carry on average
  snvsPerRegion = nrow(het) / nrow(bed)
  windowSnvs = max(5, round(minRegions / 10 * snvsPerRegion))
  calls = list()
  for (chrom in unique(het$chr)) {
    idx = which(het$chr == chrom)
    if (length(idx) < 3 * windowSnvs) next
    groups = groupedMeans(rep(0, length(idx)), rep(1, length(idx)), windowSnvs)$groups
    # per window: imbalance log-likelihood ratio minus a constant (negative on average without imbalance)
    windowLLR = sapply(split(seq_along(idx), groups), function(j) bafImbalance(het$baf[idx[j]], het$var[idx[j]], het$center[idx[j]])["llr"])
    windowLLR[is.na(windowLLR)] = 0
    segments = maximalScoringSegments(windowLLR - 4, zThreshold^2, 3 * zThreshold^2)
    for (r in seq_len(nrow(segments))) {
      sites = idx[groups %in% (segments[r,1]:segments[r,2])]
      start = het$start[sites[1]]; end = het$end[sites[length(sites)]]
      regions = which(use & bed[,1] == chrom & as.numeric(bed[,2]) >= start & as.numeric(bed[,3]) <= end)
      nSpanned = sum(bed[,1] == chrom & as.numeric(bed[,3]) >= start & as.numeric(bed[,2]) <= end)
      if (nSpanned < minRegions || length(regions) < 10) next
      if (!is.null(coverageCalls) && any(coverageCalls$chr == chrom & coverageCalls$end >= start & coverageCalls$start <= end)) next
      imbalance = unname(bafImbalance(het$baf[sites], het$var[sites], het$center[sites]))
      names(imbalance) = c("delta", "llr")
      if (length(sites) < minSnvs || is.na(imbalance["llr"]) || imbalance["llr"] < zThreshold^2 || imbalance["delta"] < 0.02) next
      # the same windows in the other samples with BAFs: an imbalance shared by the cohort is an artefact
      bafZ = bafCohortZ(bafSiteReference, bed, chrom, start, end, colnames(coverageNormalised)[sampleIndex],
                        colnames(coverageNormalised)[setdiff(if (chrom == "chrX") which(genders == gender) else seq_along(genders), sampleIndex)])
      if (!is.na(bafZ) && bafZ < zThreshold) next
      # no coverage change
      meanDeviation = sum(deviation[regions] * weights[regions]) / sum(weights[regions])
      # chrX: samples of the same sex
      others = setdiff(if (chrom == "chrX") which(genders == gender) else seq_len(ncol(coverageNormalised)), sampleIndex)
      if (length(others) < 5) next
      othersDeviation = colSums((sweep(coverageNormalised[regions, others, drop=F], 2, sampleScales[others], "/") - baseline[regions]) * weights[regions]) / sum(weights[regions])
      zCohort = (meanDeviation - median(othersDeviation)) / Qn(othersDeviation)
      own = blockSd(autosomalWindows, max(1, round(length(regions) / max(1, round(minRegions / 10)))))
      zOwn = (meanDeviation - own["location"]) / own["sd"]
      copyChange = copiesFromSqrt(meanDeviation, othersDeviation, baseline[regions[1]])
      # with a significant coverage change it is a loss or a gain (missed by the coverage segmentation)
      type = "CN-LOH"
      # (the BAF already shows an event, so a lower bar of 2.5 decides between loss/gain and CN-LOH)
      if (is.finite(zOwn) && is.finite(zCohort) && abs(zOwn) >= 2.5 && abs(zCohort) >= 2.5 && sign(zOwn) == sign(zCohort)) {
        type = ifelse(copyChange < 0, "loss", "gain")
      }
      fraction = if (type == "CN-LOH") cellFractionFromBaf(imbalance["delta"], "cnloh") else min(1, abs(copyChange))
      calls[[length(calls) + 1]] = data.frame(chr = chrom, start = start, end = end, n_regions = nSpanned, type = type,
                                              copy_number = round(2 + copyChange, 2),
                                              cell_fraction = round(fraction, 3),
                                              z_sample = round(unname(zOwn), 1), z_cohort = round(zCohort, 1),
                                              baf_snvs = length(sites), baf_cell_fraction = round(cellFractionFromBaf(imbalance["delta"], type), 3),
                                              baf_score = round(imbalance["llr"], 1), baf_z_cohort = round(bafZ, 1), stringsAsFactors = F)
    }
  }
  if (length(calls) == 0) return(NULL)
  do.call(rbind, calls)
}

writeMosaicAndROH <- function(folder, sampleName, mosaic, roh, maxChromosomes, bafsAvailable, clincnvVersion, igvTracks = TRUE) {
  calls = mosaic$calls
  nChromosomes = if (is.null(calls)) 0 else length(unique(calls$chr))
  noisy = nChromosomes > maxChromosomes
  if (!is.null(calls)) calls$filter = ifelse(noisy, "noisy_sample", "PASS")
  summary = if (noisy) {
    paste0("##mosaic events: sample looks noisy (", nChromosomes, " chromosomes with large deviations, at most ", maxChromosomes, " expected), calls are not reliable")
  } else {
    paste0("##mosaic events: ", if (is.null(calls)) 0 else nrow(calls), " on ", nChromosomes, " chromosome(s)")
  }
  fileName = file.path(folder, paste0(sampleName, "_mosaic.tsv"))
  writeLines(c("##ANALYSISTYPE=CLINCNV_GERMLINE_MOSAIC", paste0("##", clincnvVersion), paste("##Analysis finished on:", Sys.time()),
               summary, paste0("##BAF used: ", ifelse(bafsAvailable, "yes", "no")),
               paste0("##noise of the sample (sd of window copy numbers): ", round(mosaic$noiseSd, 4))), fileName)
  columns = c("chr", "start", "end", "n_regions", "length_KB", "type", "copy_number", "cell_fraction", "z_sample", "z_cohort",
              "baf_snvs", "baf_cell_fraction", "baf_score", "baf_z_cohort", "filter")
  if (is.null(calls)) {
    out = as.data.frame(matrix(nrow = 0, ncol = length(columns), dimnames = list(NULL, columns)))
  } else {
    calls$length_KB = round((calls$end - calls$start) / 1000, 1)
    out = calls[,columns]
  }
  colnames(out)[1] = "#chr"
  suppressWarnings(write.table(out, fileName, append = T, quote = F, row.names = F, sep = "\t"))
  # IGV track of the confident calls (not written for noisy samples), same format as _cnvs.seg;
  # score = the smaller of the two z-scores, value = copy number (2 for copy-neutral LOH)
  if (igvTracks && !is.null(calls) && !noisy) {
    segFile = file.path(folder, paste0(sampleName, "_mosaic_cnvs.seg"))
    writeLines(c("#type=GENE_EXPRESSION",
                 paste0("#track graphtype=points name=\"", sampleName, " mosaic calls", "\" color=0,0,255 altColor=255,0,0 maxHeightPixels=80:80:80 viewLimits=0:2:6 yLineMark=2 yLineOnOff=on"),
                 paste("ID", "chr", "start", "end", "loglik", "value", sep="\t"),
                 paste(sampleName, calls$chr, calls$start, calls$end, pmin(abs(calls$z_sample), abs(calls$z_cohort)),
                       ifelse(calls$type == "CN-LOH", 2, calls$copy_number), sep = "\t")), segFile)
  }
  if (!is.null(roh)) {
    fileName = file.path(folder, paste0(sampleName, "_ROH.tsv"))
    totalMb = round(sum(roh$end - roh$start) / 1e6, 1)
    writeLines(c("##ANALYSISTYPE=CLINCNV_GERMLINE_ROH", paste0("##", clincnvVersion), paste("##Analysis finished on:", Sys.time()),
                 paste0("##total length of ROH: ", totalMb, " Mb in ", nrow(roh), " segment(s)")), fileName)
    colnames(roh)[1] = "#chr"
    suppressWarnings(write.table(roh, fileName, append = T, quote = F, row.names = F, sep = "\t"))
  }
  summary
}
