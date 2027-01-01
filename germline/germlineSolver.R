library(party)



cn_states <- 0:8
if (opt$mosaicism) {
  source(file.path(opt$folderWithScript, "germline", "mosaicDetection.R"), local=TRUE)
  parRegionsForMosaic = parsePARForMosaic(opt$par)
}





vect_of_t_likeliks <- fast_dt_list(ncol(coverage.normalised) - 1)
vect_of_norm_likeliks <- fast_dnorm_list()
setwd(opt$folderWithScript)





startCoordOfNonInterruptedSegment = 1
shiftsOfCoverage <- c()
colours = colors()[c(30, 114, 518, 148, 93, 456, 459, 552, 256, 652, 373, 68, 6, 600, 414,30, 114, 518, 148, 93, 456, 459, 552, 256, 652, 373, 68, 6, 600, 414)]

folder_name <- paste0(opt$out, "/normal/")
if (!dir.exists(folder_name)) {
  dir.create(folder_name)
}
if (ncol(coverage.normalised) > 25) {
  covar = T
} else {
  covar = F
}

print(paste("We start to estimate covariances between neighboring regions in germline data - may take some time", Sys.time()))
setwd(opt$out)
covarianceTree = NULL
if (covar == T) {
  covarianceTree = returnTreeForCorrelation(coverage.normalised, 
                                            sdsOfGermlineSamples, sdsOfProbes, 
                                            bedFileFiltered)
}
if (is.null(covarianceTree)) {
  covar = F
}
setwd(opt$folderWithScript)
print(paste("Tree of covariances (using 2 predictors - sum of regions' lengths and log2 of distance between regions) plotted in", opt$out, Sys.time()))

positionsInPolymorphic = c()
if (!is.null(polymorphicRegions)) {
  for (chrom in unique(bedFileFiltered[,1])) {
    chromInBed = which(bedFileFiltered[,1] == chrom)
    polymorphicInsideChrom = polymorphicRegions[which(polymorphicRegions[,1] == chrom),]
    for (i in 1:nrow(polymorphicInsideChrom)) {
      whichInsideVariant <- which(as.numeric(bedFileFiltered[chromInBed,2]) >= as.numeric(polymorphicInsideChrom[i,2]) - 500 & as.numeric(bedFileFiltered[chromInBed,3]) <= as.numeric(polymorphicInsideChrom[i,3]) + 500)
      positionsInPolymorphic = c(positionsInPolymorphic, chromInBed[whichInsideVariant])
    }
  }
}
if (opt$mosaicism) {
  mosaicScales = mosaicSampleScales(coverage.normalised, bedFileFiltered)
  # centre and variance of every heterozygous SNV in the cohort (BAF files of the other samples)
  bafSiteReference = buildBafSiteReference(opt$bafFolder, colnames(coverage.normalised), bedFileFiltered, opt$mosaicMinRegions)
}
# What is the same for every sample is prepared once here and shared by the forked sample processes: the bed
# of all regions (on-target, or on- and off-target sorted together), the regions of every chromosome arm and of
# every chromosome. The processes then only allocate vectors and matrices of the size of an arm.
regionsOfArms <- function(bed) {
  lapply(seq_along(left_borders), function(l) {
    chrom = names(left_borders)[l]
    regionsOfChrom = which(bed[,1] == ifelse(chrom == "chrXP", "chrX", chrom))
    starts = as.numeric(bed[regionsOfChrom,2])
    ends = as.numeric(bed[regionsOfChrom,3])
    startOfChrom = 0
    if (chrom == "chrX" & !is.na(startX)) {
      startOfChrom = startX
    }
    list(regionsOfChrom[which(ends <= as.numeric(left_borders[[l]]) & starts >= startOfChrom)],
         regionsOfChrom[which(starts >= as.numeric(right_borders[[l]]) & ends <= ends_of_chroms[[l]])])
  })
}
armsOnTarget = regionsOfArms(bedFileFiltered)
regionsOfChromsOnTarget = split(seq_len(nrow(bedFileFiltered)), as.character(bedFileFiltered[,1]))
isPolymorphicRegion = rep(FALSE, nrow(bedFileFiltered))
isPolymorphicRegion[positionsInPolymorphic] = TRUE
if (frameworkOff == "offtargetGermline") {
  bedOnAndOffTarget = rbind(bedFileFiltered, bedFileFilteredOfftarget)
  orderOfBed = order(bedOnAndOffTarget[,1], as.numeric(bedOnAndOffTarget[,2]))
  bedOnAndOffTarget = bedOnAndOffTarget[orderOfBed,]
  armsOnAndOffTarget = regionsOfArms(bedOnAndOffTarget)
  isPolymorphicOnAndOffTarget = c(isPolymorphicRegion, rep(FALSE, nrow(bedFileFilteredOfftarget)))[orderOfBed]
  regionsOfChromsOffTarget = split(seq_len(nrow(bedFileFilteredOfftarget)), as.character(bedFileFilteredOfftarget[,1]))
}
# free the temporary objects of the steps above before the sample processes are forked
releaseFreedMemory()
print(paste("Calling started", Sys.time()))
# Calling of germline samples. Samples are independent, so with a cluster they are called in
# parallel, one forked process per sample (see parallelLapply() in generalHelpers.R).
# The loop body is kept as an unevaluated expression and run in this environment for one
# sample at a time, so it behaves exactly as the former sequential loop over all samples
# (same variables, `next` still skips a sample). It is byte-compiled once here; otherwise R's
# JIT would compile the large loop again for every sample.
solverEnvironment = environment()
germlineSampleCalling <- compiler::compile(quote(
for (sam_no in samplesOfThisJob) {
  
  outputQCFailed = T
  
  sample_name <- colnames(coverage.normalised)[sam_no]
  if (frameworkOff == "offtargetGermline") { 
    if (sample_name %in% colnames(coverage.normalised.off)) {
      sam_no_off = which(colnames(coverage.normalised.off) == sample_name)
    } else {
      sam_no_off = F
    }
  } else {
    sam_no_off = F
  }
  
  if (!is.null(opt$normalSample)) {
    if (!sample_name == opt$normalSample) {
      next
    }
  }
  print(paste("Working with germline sample", sample_name, Sys.time()))
  
  # Thresholds start from the user's values for every sample; the re-analysis loop below
  # only raises them for the current sample, so results do not depend on sample order or
  # on whether samples are called sequentially or in parallel.
  threshold = opt$scoreG
  minimum_length_of_CNV = opt$lengthG
  superRecallThreshold = opt$superRecall
  price_per_tile = 1
  main_initial_state <- 3
  
  
  localSds = sdsOfProbes * sdsOfGermlineSamples[sam_no]
  localSds[which(localSds == 0)] = median(localSds)
  
  if (sam_no_off) {
    localSdsOff = sdsOfProbesOff * sdsOfGermlineSamplesOff[sam_no_off]
    localSdsOff[which(localSdsOff == 0)] = median(localSdsOff)
  }
  
  
  if (!dir.exists(paste0(folder_name, sample_name))) {
    dir.create(paste0(folder_name, sample_name))
  } else {
    if (is.null(opt$reanalyseCohort)) next
  }
  setwd(paste0(folder_name, sample_name))
  
  
  dict_to_output = c()
  
  
  # coverage and noise level of all regions of this sample; the likelihoods are calculated arm by arm below
  if (sam_no_off) {
    globalBed = bedOnAndOffTarget
    globalArms = armsOnAndOffTarget
    globalIsPolymorphic = isPolymorphicOnAndOffTarget
    globalCoverage = c(coverage.normalised[,sam_no], coverage.normalised.off[,sam_no_off])[orderOfBed]
    globalSds = c(localSds, localSdsOff)[orderOfBed]
  } else {
    globalBed = bedFileFiltered
    globalArms = armsOnTarget
    globalIsPolymorphic = isPolymorphicRegion
    globalCoverage = coverage.normalised[,sam_no]
    globalSds = localSds
  }
  
  
  
  numberOfCNVsIsSufficientlySmall = F
  iterations = 0
  maxIteration = opt$maxNumIter
  vectorWithNumberOfOutliers <- c()
  # only autosomes are used for the fraction of outliers
  vectorOfZScores = rep(0, nrow(bedFileFiltered))
  autosomalRegions = which(!bedFileFiltered[,1] %in% c("chrX","chrY"))
  vectorOfZScores[autosomalRegions] <- (coverage.normalised[autosomalRegions,sam_no] - 1) / localSds[seq_along(autosomalRegions)]
  rm(autosomalRegions)
  while (!numberOfCNVsIsSufficientlySmall & iterations < maxIteration) {
    initial_state = main_initial_state
    found_CNVs_total <- matrix(0, nrow=0, ncol=9)
    colnames(found_CNVs_total) <- c("#chr", "start", "end", "CN_change", "loglikelihood", "no_of_regions", "length_KB", "potential_AF", "genes")
    
    iterations = iterations + 1
    for (l in 1:length(left_borders)) {
      chrom = names(left_borders)[l]
      if (chrom == "chrX" & genderOfSamples[sam_no] == "M") {
        initial_state <- 2
      } else if (chrom == "chrY" & genderOfSamples[sam_no] == "F") {
        next
      } else if (chrom == "chrY" & genderOfSamples[sam_no] == "M") {
        initial_state <- 2
      } else {
        initial_state <- 3
      }
      start = left_borders[[l]]
      end = right_borders[[l]]
      for (k in 1:2) {
        local_cn_states = cn_states
        { # one pass per arm
          output_of_plots <-  paste0(folder_name, sample_name)
          if (chrom == "chrXP") {
            chrom = "chrX"
          }
          # R would keep the temporary data of many arms before it frees any, in every process that runs in parallel.
          # A quick collection (new objects only) after every arm keeps the processes small.
          toyMatrixOfLikeliks = NULL; toybedFileFiltered = NULL
          invisible(gc(full = FALSE))
          which_to_allow = globalArms[[l]][[k]]
          which_to_allow_ontarget = armsOnTarget[[l]][[k]]
          if (length(which_to_allow) <= 1) {
            next
          }
          toyMatrixOfLikeliks = form_matrix_of_likeliks_one_sample(1, length(which_to_allow), 1, globalSds[which_to_allow], matrix(globalCoverage[which_to_allow], ncol=1), sqrt(cn_states / 2))
          if (any(globalIsPolymorphic[which_to_allow])) {
            toyMatrixOfLikeliks[globalIsPolymorphic[which_to_allow],] = 0
          }
          toybedFileFiltered = globalBed[which_to_allow,]
          # taken from the table once, not again for every CNV
          startsOnTarget = as.numeric(bedFileFiltered[which_to_allow_ontarget,2])
          endsOnTarget = as.numeric(bedFileFiltered[which_to_allow_ontarget,3])
          found_CNVs <- as.matrix(find_all_CNVs(minimum_length_of_CNV, threshold, price_per_tile, initial_state, toyMatrixOfLikeliks, initial_state))
          found_CNVs_recall = NULL
          if (superRecallThreshold < opt$scoreG) {
            if (nrow(found_CNVs) > 0) {
              for (z in 1:nrow(found_CNVs)) {
                startOfCNV = found_CNVs[z,2]
                endOfCNV = found_CNVs[z,3]
                toyMatrixOfLikeliks[max(1, startOfCNV - 1):min(endOfCNV + 1, nrow(toyMatrixOfLikeliks)),] = 0
              }
            }
            found_CNVs_recall <- as.matrix(find_all_CNVs(0, superRecallThreshold, 0, initial_state, toyMatrixOfLikeliks, initial_state))
          }
          if (!is.null(found_CNVs_recall)) {
            found_CNVs = rbind(found_CNVs, found_CNVs_recall)
          }
          
          
          # Due to inroduction of covariances intermediate probes we need to remap our variants back to the original bedFileFiltered
          if (covar & nrow(found_CNVs) > 0) {
            for (z in 1:nrow(found_CNVs)) {
              startOfFoundCNV = as.numeric(toybedFileFiltered[found_CNVs[z,2], 2])
              endOfFoundCNV = as.numeric(toybedFileFiltered[found_CNVs[z,3], 3])
              
              valuesInsideBed = which_to_allow_ontarget[which(startsOnTarget >= startOfFoundCNV & endsOnTarget <= endOfFoundCNV)]
              if (length(valuesInsideBed) > 1) {
                listForLikeliks = form_matrix_of_likeliks_one_sample_with_cov(1, ncol(coverage.normalised), sam_no, localSds[valuesInsideBed], coverage.normalised[valuesInsideBed,,drop=F], sqrt(local_cn_states / 2), covarianceTree, bedFileFiltered[valuesInsideBed,], threshold)
                if (!is.null(listForLikeliks)) {
                  matrix_of_likeliks_with_covar_CNV <- listForLikeliks[[1]]
                  bedFileFilteredWithArtificialProbesCNV = listForLikeliks[[2]]
                  scoreToAdd = sum(matrix_of_likeliks_with_covar_CNV[,found_CNVs[z,4]] - matrix_of_likeliks_with_covar_CNV[,initial_state])
                  found_CNVs[z,1] = as.numeric(found_CNVs[z,1]) + scoreToAdd
                }
              }
              
            }
            
          }
          
          toySizesOfPointsFromLocalSds = 0.1 / localSds[which_to_allow]
          toyCoverageGermline = coverage.normalised[which_to_allow_ontarget,sam_no]
          
          if (nrow(found_CNVs) > 0) {
            alleleFrequency = rep(1 / ncol(coverage.normalised), nrow(found_CNVs))
            for (i in 1:nrow(found_CNVs)) {
              whichOnTarget = which(startsOnTarget >= as.numeric(toybedFileFiltered[found_CNVs[i,2],2]) &
                                      endsOnTarget <= as.numeric(toybedFileFiltered[found_CNVs[i,3],3])
              )
              cnState = local_cn_states[found_CNVs[i,4]]
              if (chrom %in% c("chrX", "chrY")) {
                allowedSamples <- which(genderOfSamples == genderOfSamples[sam_no])
              } else {
                allowedSamples = 1:ncol(coverage.normalised)
              }
              if (length(whichOnTarget) > 0) {
                mediansOfCoveragesInsideTheCohort <- apply(coverage.normalised[which_to_allow_ontarget[whichOnTarget],allowedSamples,drop=F], 2, median)
                if (cnState < 2 ) {
                  alleleFrequency[i] = length(which(mediansOfCoveragesInsideTheCohort < (1 - (1 - sqrt(1/2)) / 2))) / length(allowedSamples)
                }
                if (cnState < 1 & chrom %in% c("chrX", "chrY") & genderOfSamples[sam_no] == "M") {
                  alleleFrequency[i] = length(which(mediansOfCoveragesInsideTheCohort < sqrt(1/2) / 2)) / length(allowedSamples)
                }
                if (cnState > 2 ) {
                  alleleFrequency[i] = length(which(mediansOfCoveragesInsideTheCohort > (1 + (sqrt(3/2) - 1) / 2))) / length(allowedSamples)
                }
                if (cnState > 1 & chrom %in% c("chrX", "chrY") & genderOfSamples[sam_no] == "M") {
                  alleleFrequency[i] = length(which(mediansOfCoveragesInsideTheCohort > (1 - (1 - sqrt(1/2)) / 2))) / length(allowedSamples)

                }
              } else {
                alleleFrequency[i] = -1.0
              }
            }
          }
          
          if (!chrom %in% c("chrX", "chrY")) {
            vectorOfZScoresLocaL = vectorOfZScores[which_to_allow]
            if (length(vectorOfZScoresLocaL) > 10)
              vectorWithNumberOfOutliers = c(vectorWithNumberOfOutliers, 
                                             length(which(vectorOfZScoresLocaL > qnorm(0.975) | vectorOfZScoresLocaL < qnorm(0.025))) / length(vectorOfZScoresLocaL))
          }
          
          ### IGV PLOTTING
          # coverage of all data points (on- and off-target) of this arm, used by the IGV tracks and plotFoundCNVs()
          if (sam_no_off) {
            toyCoverageGermline = globalCoverage[which_to_allow]
          }
          if (opt$visulizationIGV) {
            if(opt$debug) {
              print("START OF IGV PLOTTING")
            }
            
            outputFileNameCNVs <- paste0(folder_name, sample_name, "/", sample_name, "_cnvs.seg")
            outputFileNameDots <- paste0(folder_name, sample_name, "/", sample_name, "_cov.seg")
            reverseFunctionUsedToTransform = function(x, chrom) {return((2 * x ** 2))}
            outputSegmentsAndDotsFromListOfCNVs(toybedFileFiltered, found_CNVs, start, end, outputFileNameCNVs, 
                                                outputFileNameDots, sample_name, toyCoverageGermline, reverseFunctionUsedToTransform, local_cn_states, globalSds[which_to_allow], outputQCFailed)
            outputQCFailed = F
            if(opt$debug) {
              print("END OF IGV PLOTTING")
            }
          }
          ### END OF IGV PLOTTING
          
          
          
          if (nrow(found_CNVs) > 0) {
            # UNCOMMENT FOR PLOTTING!!!
            
            cnvsToWriteOut <- plotFoundCNVs(found_CNVs, toyCoverageGermline, toybedFileFiltered, output_of_plots, chrom, local_cn_states, 
                                            toySizesOfPointsFromLocalSds,alleleFrequency, plottingOfPNGs)
            if (found_CNVs[1,1] != -1000) {
              found_CNVs_total = rbind(found_CNVs_total, cnvsToWriteOut)
            }
            for (i in 1:nrow(found_CNVs)) {
              
              CNVnamesInside <- unlist(unique(toybedFileFiltered[found_CNVs[i,2]:found_CNVs[i,3],4]))
              if(opt$debug) {
                print(CNVnamesInside)
              }
              
              CNVentry = matrix(c(sample_name, chrom, toybedFileFiltered[found_CNVs[i,2],2], toybedFileFiltered[found_CNVs[i,3],3], 
                                  paste(CNVnamesInside, collapse=", "),
                                  found_CNVs[i,4] - 1, 
                                  found_CNVs[i,5]),
                                nrow=1)
              if(opt$debug) {
                print(CNVentry)
              }
            }
          }
        }
      }
      if (length(which(as.numeric(found_CNVs_total[,5]) > threshold)) > opt$maxNumGermCNVs & iterations != maxIteration) {
        break
      }
    }
    if (length(which(as.numeric(found_CNVs_total[,5]) > threshold))  < opt$maxNumGermCNVs) {
      numberOfCNVsIsSufficientlySmall = T
      break
    } else {
      if (iterations < maxIteration) {
        print("Sample had too many CNVs. We re-analyse it with stricter thresholds")
        superRecallThreshold = superRecallThreshold + opt$superRecall
        threshold = threshold + 20
        minimum_length_of_CNV = minimum_length_of_CNV + 1
        unlink(paste0(folder_name, sample_name), recursive = T)
        dir.create(paste0(folder_name, sample_name))
      }
    }
  }
  
  pvaluesForCNVs <- rep(NA, nrow(found_CNVs_total))
  if (nrow(found_CNVs_total) > 0) {
    for (i in 1:nrow(found_CNVs_total)) {
      regionsOfChrom = regionsOfChromsOnTarget[[found_CNVs_total[i,1]]]
      coordsInBedOn = regionsOfChrom[which(as.numeric(bedFileFiltered[regionsOfChrom,2]) >= as.numeric(found_CNVs_total[i,2]) & as.numeric(bedFileFiltered[regionsOfChrom,3]) <= as.numeric(found_CNVs_total[i,3]))]
      if (length(coordsInBedOn) > 0) {
        valueOfSample = median(coverage.normalised[coordsInBedOn,sam_no])
        if (!chrom %in% c("chrX","chrY")) {
          valueOfOthers = apply(coverage.normalised[coordsInBedOn,-sam_no,drop=F],2,median)
        } else {
          valueOfOthers = apply(coverage.normalised[coordsInBedOn,which(genderOfSamples == genderOfSamples[sam_no]),drop=F],2,median)
        }
        sdOfOthers = Qn(valueOfOthers)
        pval = 2 * (pnorm(-abs(valueOfSample - median(valueOfOthers)) / sdOfOthers))
        pvaluesForCNVs[i] = pval
      } else {
        if (sam_no_off > 0) {
          regionsOfChrom = regionsOfChromsOffTarget[[found_CNVs_total[i,1]]]
          coordsInBedOff = regionsOfChrom[which(as.numeric(bedFileFilteredOfftarget[regionsOfChrom,2]) >= as.numeric(found_CNVs_total[i,2]) & as.numeric(bedFileFilteredOfftarget[regionsOfChrom,3]) <= as.numeric(found_CNVs_total[i,3]))]
          if (length(coordsInBedOff) > 0) {
            valueOfSample = median(coverage.normalised.off[coordsInBedOff,sam_no_off])
            if (!chrom %in% c("chrX","chrY")) {
              valueOfOthers = apply(coverage.normalised.off[coordsInBedOff,-sam_no,drop=F],2,median)
            } else {
              valueOfOthers = apply(coverage.normalised.off[coordsInBedOff,which(genderOfSamples == genderOfSamples[sam_no]),drop=F],2,median)
            }
          }
        }
        sdOfOthers = Qn(valueOfOthers)
        pval = 2 * (pnorm(-abs(valueOfSample - median(valueOfOthers)) / sdOfOthers))
        pvaluesForCNVs[i] = pval
      }
    }
    pvaluesForCNVs = p.adjust(pvaluesForCNVs, method="fdr")
    found_CNVs_total = cbind(found_CNVs_total, format(round(pvaluesForCNVs, 5), scientific = F))
    colnames(found_CNVs_total)[ncol(found_CNVs_total)] = "qvalue"
  }
  
  ### FDR
  if (as.numeric(opt$fdrGermline) != 0) {
    # the permutations need the likelihoods of all on-target regions
    matrix_of_likeliks_for_FDR <- form_matrix_of_likeliks_one_sample(1, nrow(coverage.normalised), sam_no, localSds, coverage.normalised, sqrt(cn_states / 2))
    matrix_of_likeliks_for_FDR[isPolymorphicRegion,] = 0
    positionsToExclude = c()
    for (z in 1:nrow(found_CNVs_total)) {
      if (as.numeric(found_CNVs_total[z,5] > 200)) {
        positionsToExclude = c(positionsToExclude, which(bedFileFiltered[,1] == found_CNVs_total[z,1] & as.numeric(bedFileFiltered[,2]) >= as.numeric(found_CNVs_total[z,2])
                                                         & as.numeric(bedFileFiltered[,3]) <= as.numeric(found_CNVs_total[z,3])))
      }
    }
    matrix_of_likeliks_for_FDR = matrix_of_likeliks_for_FDR[-union( which(bedFileFiltered[,1] %in% c("chrX", "chrY")) ,  positionsToExclude),]
    numberOfIterationsForFDR = as.numeric(opt$fdrGermline)
    print(paste("Started to perform FDR permutations", Sys.time()))
    stepLikeChromosome = floor(nrow(matrix_of_likeliks_for_FDR) / 22)
    for (z in seq(from=1, to=nrow(matrix_of_likeliks_for_FDR) - stepLikeChromosome - 1, by=stepLikeChromosome)) {
      matrix_of_likeliks_for_FDR_part = matrix_of_likeliks_for_FDR[z:(z + stepLikeChromosome),]
      detectedFalseCNVs <- foreach(i=1:numberOfIterationsForFDR, .combine="rbind") %dopar% {
        shuffledMatrixOfLikelis = matrix_of_likeliks_for_FDR_part[sample(1:nrow(matrix_of_likeliks_for_FDR_part)),1:(main_initial_state + 2)]
        detectedCnvs <- find_all_CNVs(minimum_length_of_CNV, threshold, price_per_tile, main_initial_state, shuffledMatrixOfLikelis, main_initial_state)
        detectedCnvs
      }
    }
    print(paste("Fnished to perform FDR permutations", Sys.time()))
    detectedDeletions <-  detectedFalseCNVs[which(detectedFalseCNVs[,4] < main_initial_state),1:4,drop=F]
    detectedDuplications <-  detectedFalseCNVs[which(detectedFalseCNVs[,4] > main_initial_state),1:4,drop=F]
    
    
    if (nrow(detectedDeletions) > 0) {
      thresholdsDel = sort(-1 * unique(detectedDeletions[,1]))
      fdrThreshold = 0.05
      currentThresholdDel = thresholdsDel[i]
      for (i in 1:length(thresholdsDel)) {
        currentThresholdDel = thresholdsDel[i]
        FDR = length(which(-1 * detectedDeletions[,1] > currentThresholdDel)) / (length(which(!found_CNVs_total[,1] %in% c("chrX", "chrY") & as.numeric(found_CNVs_total[,4]) < 2 & as.numeric(found_CNVs_total[,5]) > currentThresholdDel)) )
        if (FDR < fdrThreshold) {
          break
        }
      }
      currentThresholdDel = currentThresholdDel + 1
    } else {
      currentThresholdDel = threshold
    }
  
    if (nrow(detectedDuplications) > 0) {
      thresholdsDup = sort(-1 * unique(detectedDuplications[,1]))
      fdrThreshold = 0.05
      currentThresholdDup = thresholdsDup[i]
      for (i in 1:length(thresholdsDup)) {
        currentThresholdDup = thresholdsDup[i]
        FDR = length(which(-1 * detectedDuplications[,1] > currentThresholdDel)) / (length(which(!found_CNVs_total[,1] %in% c("chrX", "chrY") & as.numeric(found_CNVs_total[,4]) > 2 & as.numeric(found_CNVs_total[,5]) > currentThresholdDup)) )
        if (FDR < fdrThreshold) {
          break
        }
      }
      currentThresholdDup = currentThresholdDup + 1
    } else {
      currentThresholdDup = threshold
    }
    
    columnOfFilter = matrix("NOT PASS", ncol=1, nrow=nrow(found_CNVs_total))
    for (i in 1:nrow(found_CNVs_total)) {
      if (as.numeric(found_CNVs_total[i,4]) < 2) {
        if (as.numeric(found_CNVs_total[i,5]) > currentThresholdDel) columnOfFilter[i] = "PASS"
      } else {
        if (as.numeric(found_CNVs_total[i,5]) > currentThresholdDup) columnOfFilter[i] = "PASS"
      }
    }
    found_CNVs_total = cbind(found_CNVs_total, columnOfFilter)
    colnames(found_CNVs_total)[ncol(found_CNVs_total)] = "FDR_filter"
  }
  
  
  # large mosaic events and runs of homozygosity (report only, see germline/mosaicDetection.R)
  mosaicSummaryLine = c()
  if (opt$mosaicism) {
    print(paste("Mosaic event detection for sample", sample_name, Sys.time()))
    bafsOfSample = readGermlineBaf(opt$bafFolder, sample_name)
    mosaicResult = detectMosaicEvents(coverage.normalised, bedFileFiltered, sdsOfProbes, sam_no, genderOfSamples,
                                      found_CNVs_total[,1:3,drop=F], bafsOfSample, opt$mosaicMinRegions,
                                      opt$mosaicMaskVariable, opt$mosaicZ, parRegionsForMosaic, mosaicScales,
                                      bafSiteReference, opt$rohMinSNVs, sdsOfGermlineSamples[sam_no])
    rohResult = NULL
    if (!is.null(bafsOfSample)) {
      germlineDeletions = found_CNVs_total[as.numeric(found_CNVs_total[,4]) < 2, 1:3, drop=F]
      germlineDeletions[germlineDeletions[,1] == "chrXP", 1] = "chrX"
      rohResult = detectROH(bafsOfSample, genderOfSamples[sam_no], germlineDeletions, opt$rohMinSNVs)
    }
    mosaicSummaryLine = writeMosaicAndROH(paste0(folder_name, sample_name), sample_name, mosaicResult, rohResult,
                                          opt$mosaicMaxChromosomes, !is.null(bafsOfSample), clincnvVersion, opt$visulizationIGV)
  }

  finalPValue = 1.0
  fileToOut <- paste0(folder_name, sample_name, paste0("/", sample_name, "_cnvs.tsv"))
  fileConn<-file(fileToOut)
  was_denoising_used = ""
  if (opt$denoise > 0) {
    was_denoising_used =  paste0(", denoising value used: ", as.character(opt$denoise))
  }
  writeLines(c(
    paste0("##ANALYSISTYPE=CLINCNV_GERMLINE_SINGLE"), 
    paste0("##", clincnvVersion), 
    paste("##Analysis finished on:", Sys.time()),
    paste("##gender of sample:", genderOfSamples[sam_no], collapse = " "),
    paste("##number of iterations:", iterations, was_denoising_used, collapse = " "), 
    paste("##quality used at final iteration:", threshold, collapse = " "), 
    paste("##was it outlier after clustering:", outliersByClustering[sam_no], collapse = " "),
    paste("##fraction of outliers:", round(median(vectorWithNumberOfOutliers), digits=3), collapse = " "),
    mosaicSummaryLine), fileConn)
  close(fileConn)
  found_CNVs_total[,7] = (format(as.numeric(found_CNVs_total[,7]), nsmall=3))
  found_CNVs_total[,8] = (format(as.numeric(found_CNVs_total[,8]), nsmall=3))
  found_CNVs_total[which(found_CNVs_total[,1] == "chrXP"),1] = "chrX"
  found_CNVs_total[which(is.na(found_CNVs_total[,9]) | found_CNVs_total[,9] == "na"),9] = "" 
  write.table(found_CNVs_total, file = fileToOut, quote=F, row.names = F, sep="\t", append = T)
}
), env = solverEnvironment)

callGermlineSample <- function(sampleNumber) {
  assign("samplesOfThisJob", sampleNumber, envir = solverEnvironment)
  eval(germlineSampleCalling, envir = solverEnvironment)
  return(TRUE)
}
removePartialSampleOutput <- function(sampleNumber) {
  unlink(paste0(folder_name, colnames(coverage.normalised)[sampleNumber]), recursive = T)
}
samplesCalled = parallelLapply(1:ncol(coverage.normalised), callGermlineSample, beforeRetry = removePartialSampleOutput)
setwd(opt$folderWithScript)
print(paste("Calling finished", Sys.time()))


