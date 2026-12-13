# Which chromosome arms are allele-balanced (BAF 0.5 at heterozygous SNPs)? Used to find the diploid baseline
# (tumor-normal: determineAllowedChroms, tumor-only: tumorOnlyAllowedArms).
#
# Before, an arm counted as balanced when at most about 5% of its heterozygous SNPs had a BAF significantly
# different from 0.5 by a binomial test. Real BAF is noisier than binomial (capture and reference bias, library
# effects; in tumor-only mode no normal cancels them), so in noisy samples truly balanced arms failed the test
# and the baseline was taken from the few arms that passed.
#
# Now every SNP's alternative allele count is beta-binomial around center +- d (a 50/50 mixture: either
# haplotype can carry the extra copies), with one overdispersion rho per sample and one imbalance d per arm.
# rho is shared by all arms, so it measures the sample's noise; real CNAs end up in the d of their arm. rho is
# identifiable because depth varies (binomial noise shrinks with depth, the overdispersion part does not).
# An arm is balanced when d = 0 is not rejected: likelihood ratio 2 (logL(best d) - logL(d = 0)) below
# qchisq(0.999, 1).

bafArmBalanceGridD = seq(0, 0.4, by = 0.01)
bafArmBalanceGridRho = c(0, 0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.05, 0.08, 0.12, 0.2)
bafArmBalanceThreshold = qchisq(0.999, 1)

logBetaBinomial <- function(k, n, p, rho) {
  if (rho < 1e-6) return(dbinom(k, n, p, log = TRUE))
  a = p * (1 - rho) / rho
  b = (1 - p) * (1 - rho) / rho
  lchoose(n, k) + lbeta(k + a, n - k + b) - lbeta(a, b)
}

# alt, depth: allele counts of heterozygous SNPs; arm: arm index (1..nArms) of every SNP; center: BAF of a
# balanced site (the sample's heterozygous allele shift, about 0.5).
# Returns rho, and per arm: number of SNPs, fitted imbalance d and the likelihood ratio of d against d = 0.
fitArmBalance <- function(alt, depth, arm, nArms, center = 0.5) {
  keep = which(!is.na(alt) & !is.na(depth) & depth > 0 & !is.na(arm))
  alt = alt[keep]; depth = depth[keep]; arm = arm[keep]
  armFactor = factor(arm, levels = 1:nArms)
  nPerArm = as.vector(table(armFactor))
  if (length(alt) == 0) return(list(rho = NA, n = nPerArm, d = rep(NA, nArms), LR = rep(NA, nArms)))
  perRho = lapply(bafArmBalanceGridRho, function(rho) {
    M = sapply(bafArmBalanceGridD, function(d) {
      l1 = logBetaBinomial(alt, depth, max(1e-4, center - d), rho)
      l2 = logBetaBinomial(alt, depth, min(1 - 1e-4, center + d), rho)
      m = pmax(l1, l2)
      m + log(0.5 * exp(l1 - m) + 0.5 * exp(l2 - m))
    })
    if (is.null(dim(M))) M = matrix(M, nrow = 1)
    S = rowsum(M, arm)
    full = matrix(0, nrow = nArms, ncol = ncol(M))
    full[as.integer(rownames(S)), ] = S
    full
  })
  totals = sapply(perRho, function(A) sum(apply(A, 1, max)))
  best = which.max(totals)
  A = perRho[[best]]
  dHat = bafArmBalanceGridD[apply(A, 1, which.max)]
  LR = 2 * (apply(A, 1, max) - A[, 1])
  dHat[nPerArm == 0] = NA
  LR[nPerArm == 0] = NA
  list(rho = bafArmBalanceGridRho[best], n = nPerArm, d = dHat, LR = LR)
}

# Allowed (balanced) arms from the fit, with the same fallbacks as before: arms with few SNPs or LOH
# (forceImbalanced) are never balanced; the least imbalanced arms fill up to the 6 best, and all arms are used
# if fewer than 3 qualify.
chooseBalancedArms <- function(fit, minSNPs = 16, forceImbalanced = NULL) {
  score = fit$LR
  score[is.na(score) | fit$n < minSNPs] = Inf
  if (!is.null(forceImbalanced)) score[forceImbalanced] = Inf
  allowed = which(score <= bafArmBalanceThreshold)
  sixth = sort(score)[min(6, length(score))]
  nextBest = which(score > bafArmBalanceThreshold & score < sixth)
  if (length(union(allowed, nextBest)) < 3) nextBest = seq_along(score)
  list(allowed = allowed, nextBest = setdiff(nextBest, allowed), score = score)
}
