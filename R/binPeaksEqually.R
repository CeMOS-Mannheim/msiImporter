#' Bin peaks with equal bin sizes
#'
#' This functions bins lists of `MassPeaks` objects into equally sized bins for subsequent
#' batch/multivariate analysis. This is experimental.
#'
#' @param l a list of `MassPeaks` objects to be binned.
#' @param breakpoints a vector, identical to `vec` argument of `?findInterval` function.
#' This will be the new mass axis in Dalton.
#' @param drop a logical, whether to drop empty bins. If FALSE, empty bins are populated
#' with a noise value which equals the median of all calculated noise values of all
#' measured peaks in a given spectrum i.e. `noise <- median(l@intensity/l@snr)`.
#' Use this with care!
#'
#' @return returns a list of `MassPeaks` objects (see `MALDIquant` documentation) with equally
#' sized bins as provided by the argument `vec`. For every bin, the respective mass is calculated
#' as the center between the respective breakpoints, the intensity is taken as the sum of all
#' peaks' intensities that fall within the same bin, SNR and fwhm values are taken as the mean
#' of all snr and fwhm values that fall within a bin.
#'
#' @export
#'
#' @author Denis Abu Sammour, \email{d.abu-sammour@hs-mannheim.de}
#'
#' @examples
#' # preprocess as usual
#'
#' # do usual peak binning
#' peaksList <- MALDIquant::binPeaks(peaksList,
#'     tolerance = moleculaR::getFwhm(fwhmObj, 400)/400,
#'     method = "relaxed")
#'
#' # do peak filtering in moleculaR
#' testData <- moleculaR::filterPeaks(peaksList, minFreq = 0.1)
#'
#' # merge peaks
#' ref <- MALDIquant::mergeMassPeaks(testData)
#'
#' # create a reference mass axis: create break points such that they
#' # fall in-between the ref masses
#' refMassAxis <- ref@mass
#'
#' # make sure it's sorted
#' refMassAxis <- sort(refMassAxis)
#'
#' # differences between adjacent mass points
#' d <- diff(refMassAxis)
#'
#' # calculate midpoints between masses
#' midpoints <- refMassAxis[-length(refMassAxis)] + d / 2
#'
#' # add first and last breakpoint
#' bp <- c(refMassAxis[1] - d[1],
#'       midpoints,
#'       refMassAxis[length(refMassAxis)] + d[length(d)])
#'
#' # save bp and use it for all subsequent datasets
#' saveRDS(bp, file = "unifiedMassAxis.rds")
#'
#' # now use binPeaksEqually with drop=FALSE and custom break points
#' binnedData <- msiImporter::binPeaksEqually(
#'     l = testData, breakpoints = bp, drop = FALSE)

binPeaksEqually <- function(l, breakpoints, drop = TRUE){

      if(drop){

            if(MALDIquant::isMassPeaks(l)){
                  return(.doBinningDrop(l, breakpoints))
            }
            if(MALDIquant::isMassPeaksList(l)){
                  return(lapply(l, .doBinningDrop, breakpoints = breakpoints))
            }

      } else {

            if(MALDIquant::isMassPeaks(l)){
                  return(.doBinningNoDrop(l, breakpoints))
            }
            if(MALDIquant::isMassPeaksList(l)){
                  return(lapply(l, .doBinningNoDrop, breakpoints = breakpoints))
            }
      }

      stop("l is not an object of type 'MassPeaks' or a list thereof. \n")

}

.doBinningDrop <- function(l, breakpoints = seq(min(l@mass), max(l@mass), 0.5)){


      fwhmAvailable <- !is.null(l@metaData$fwhm)

      # find intervals
      idx <- findInterval(x = l@mass, vec = breakpoints, rightmost.closed = TRUE)

      #split
      .ints <- split(x = l@intensity, f = idx, drop = TRUE)
      .snr <- split(x = l@snr, f = idx, drop = TRUE)


      # combine
      .mass <- (diff(breakpoints)/2) + breakpoints[-length(breakpoints)]
      .mass <- .mass[as.integer(names(.ints))]
      .ints <- unname(sapply(.ints, sum, USE.NAMES = FALSE))
      .snr <- unname(sapply(.snr, mean, USE.NAMES = FALSE))

      # metadata
      md <- l@metaData

      # fwnm
      if(fwhmAvailable){
            .fwhm <- split(x = l@metaData$fwhm, f = idx, drop = TRUE)
            .fwhm <- unname(sapply(.fwhm, mean, USE.NAMES = FALSE))
            md$fwhm <- .fwhm
      }


      MALDIquant::createMassPeaks(mass = .mass,
                                  intensity = .ints,
                                  snr = .snr,
                                  metaData = md)

}



.doBinningNoDrop <- function(l, breakpoints = seq(min(l@mass), max(l@mass), 0.5)){


      fwhmAvailable <- !is.null(l@metaData$fwhm)

      # find mean noise value
      # mun <- mean(l@intensity/l@snr)
      # sigman <- sd(l@intensity/l@snr)
      n <- median(l@intensity/l@snr)

      # find intervals
      idx <- cut(x = l@mass, breaks = breakpoints, include.lowest = TRUE)

      #split
      .ints <- split(x = l@intensity, f = idx, drop = FALSE) # keeping empty bins
      .snr <- split(x = l@snr, f = idx, drop = FALSE) # keeping empty bins


      # combine
      .mass <- (diff(breakpoints)/2) + breakpoints[-length(breakpoints)]
      .ints <- unname(sapply(.ints, sum, USE.NAMES = FALSE))
      .snr <- unname(sapply(.snr, mean, USE.NAMES = FALSE))

      # replace NAs (empty intensity bins) with randomly generate noise
      emptyBins <- which(is.na(.ints))

      if(length(emptyBins) > 0){
            #.ints[emptyBins] <- abs(rnorm(length(emptyBins), mun, sigman))
            .ints[emptyBins] <- n
            .snr[emptyBins] <- 1
      }


      # metadata
      md <- l@metaData

      # fwnm
      if(fwhmAvailable){
            .fwhm <- split(x = l@metaData$fwhm, f = idx, drop = FALSE)
            .fwhm <- unname(sapply(.fwhm, mean, USE.NAMES = FALSE))

            if(length(emptyBins) > 0){
                  nonEmptyBins <- which(!(is.na(.ints)))

                  bins <- findInterval(emptyBins, nonEmptyBins, all.inside = T)

                  binCenters <- (diff(.fwhm[nonEmptyBins])/2) + .fwhm[nonEmptyBins][-length(.fwhm[nonEmptyBins])]

                  .fwhm[emptyBins] <- binCenters[bins]

            }

            md$fwhm <- .fwhm

      }


      MALDIquant::createMassPeaks(mass = .mass,
                                  intensity = .ints,
                                  snr = .snr,
                                  metaData = md)

}

# test - a more efficient version of .doBinningDrop

.doBinningDropTest <- function(l, breakpoints){

      # checks
      stopifnot(MALDIquant::isMassPeaksList(l))

      if(is.unsorted(breakpoints)){
            stop("breakpoints must be in increasing order.\n")
      }


      # flag to check if fwhm info is available
      fwhmAvailable <- !is.null(l[[1]]@metaData$fwhm)


      # store original mass sample id
      nn <- lengths(l)
      nonEmpty <- nn != 0L
      samples <- rep.int(seq_along(l), nn)


      # all mass
      mass <- unname(unlist(lapply(l[nonEmpty], function(x)x@mass),
                            recursive = FALSE, use.names = FALSE))

      # all intensities
      intensities <- unname(unlist(lapply(l[nonEmpty], function(x)x@intensity),
                                   recursive = FALSE, use.names = FALSE))

      # all snr
      snr <- unname(unlist(lapply(l[nonEmpty], function(x)x@snr),
                           recursive = FALSE, use.names = FALSE))

      if(fwhmAvailable){
            # all fwhm
            fwhm <- unname(unlist(lapply(l[nonEmpty], function(x)x@metaData$fwhm),
                                  recursive = FALSE, use.names = FALSE))
      }

      # sort values by mass
      s <- sort.int(mass, index.return=TRUE)

      mass <- s$x
      intensities <- intensities[s$ix]
      snr <- snr[s$ix]
      samples <- samples[s$ix]
      if(fwhmAvailable)
            fwhm <- fwhm[s$ix]


      # find intervals
      whichBin <- findInterval(x = mass, vec = breakpoints, rightmost.closed = TRUE)

      # # split according to samples
      # .whichBin <- split(x = whichBin, f = samples, drop = TRUE)
      # .mass <- split(x = mass, f = samples, drop = TRUE)
      # .intensities <- split(x = intensities, f = samples, drop = TRUE)
      # .snr <- split(x = snr, f = samples, drop = TRUE)
      # if(fwhmAvailable)
      #       .fwhm <- split(x = fwhm, f = samples, drop = TRUE)


      lIdx <- split(seq_along(mass), samples, drop = TRUE)


      # do binning spectra-wise
      l[nonEmpty] <- lapply(seq_along(lIdx), function(i){

            # bins
            .whichBin <- whichBin[i]

            # mass
            #.mass <- mass[i]
            .mass <- (diff(breakpoints)/2) + breakpoints[-length(breakpoints)]
            .mass <- .mass[unique(.whichBin)]

            # intensities
            .ints <- intensities[i]

            # snr
            .snr <- snr[i]

            # metadata
            md <- l[nonEmpty][[i]]@metaData

            # fwnm
            if(fwhmAvailable){
                  .fwhm <- fwhm[i]

                  md$fwhm <- .fwhm
            }


            MALDIquant::createMassPeaks(mass = .mass,
                                        intensity = .ints,
                                        snr = .snr,
                                        metaData = md)

      })

      l


}

# ## ------------------ For later
#  # Now construc a fuzzy histogram; the bins will be computed based on contributions rather than crisp belonging:
#
#   r              = range(mass(data_norm[[1]]))     # The range of the mz values (dalton)
#   len            = r[2] - r[1]                # the length of the mz interval (dalton)
#   numBins        = 1000
#   binSize        = len / numBins                 # let wid be the bin width so in this case wid = 1.7 dalton
#   binCenters     = seq((r[1] + (binSize / 2)), r[2], binSize) # h will denote the bin centers in dalton.
#   H              = vector(mode = "numeric", length = numBins) # This will hold the histogram results.
#   H_list         = setNames(object = vector(mode = "list", length = nrow(ROIs_dims)), nm = ROIs_dims$ROI_name)
#   names(H)       = binCenters
#
#   rm(binCenters); gc() # remove unnecessary variables.
#
#   #% So now we have 1000 bins, then we devide the mz over 1000 bins i.e. (2000 - 300) / 9 = 1.7 daltons per bin.
#   #% Therfore, each bin is centered at (300 + (1.7 / 2)) + (1.7 * i) where i = 0 : 999.
#   #% Whenever we get a mz values and intensity value , we need 1st to decide to which bin it belongs and
#   #% how far it is from the upper and lower bounds of the bin (to calculate the contribution) and then scale it by the
#   #% intensity value.
#
#   tic = proc.time()
#   cat("\nFuzzy binning is in progress ... \n")
#   for(iROI in 1 : length(coords_list))
#   {
#     #// re-initialize H with 0 at each ROI
#     H[] = 0
#
#
#     #// Extract the pixels of each ROI
#     plistStrings = apply(MALDIquant::coordinates(p_list), 1, paste, collapse = ",")           #holds the rows as strings
#     roiStrings   = apply(coords_list[[iROI]], 1, paste, collapse = ",") # holds the rows as strings (for camparison)
#
#     idx          = which(plistStrings %in% roiStrings)  # which indices of p_list are in ROI[[n]]
#
#     #//subset p_list for the current ROI:
#     p_ROI        = p_list[idx]
#
#
#     cat("\n")
#
#     for (ipix in 1 : length(p_ROI))
#     {
#       cat("\rFuzzy binning  -> pixel = ", ipix, "of", length(p_ROI), "pixels in ROI ", iROI)
#
#       leftBinIndex  = round((mass(p_ROI[[ipix]]) - r[1]) / binSize)
#       rightBinIndex = leftBinIndex + 1
#
#       # Now find the bin center to the left:
#       leftBinCenter = ((leftBinIndex - 0.5) * binSize) + r[1]
#
#       # Compute the contribution via distance to the center weighted by the intensity:
#       rightPortions = mass(p_ROI[[ipix]]) - leftBinCenter
#       leftPortions  = binSize - rightPortions
#       rightPortions = rightPortions / binSize
#       leftPortions  = leftPortions  / binSize
#
#       # Fixing the issue when the mz values are close to the min value (here 300 dalton), in other words,
#       # mz values that are on the left side of the smalles lowerst leftBinCenter. These will have both
#       # leftBinIndex and rightBinIndex as 1. The same goes for the values that are higher than the highest
#       # rightBinIndex.
#       leftBinIndex[leftBinIndex == 0] = 1
#       rightBinIndex[rightBinIndex == (numBins + 1)] = numBins
#
#       # For each leftBinIndex take the intensity multipy by the leftPortions and put them into the histogram:
#       H[leftBinIndex]  = H[leftBinIndex] + (intensity(p_ROI[[ipix]]) * leftPortions)
#
#       # For each rightBinIndex take the intensity multipy by the rightPortions and out them into the histogram:
#       H[rightBinIndex] = H[rightBinIndex] + (intensity(p_ROI[[ipix]]) * rightPortions)
#
#     } # end of ipix loop
#
#     # Scale H by the number of pixels that generated this histogram:
#     H_list[[iROI]]                = H / length(p_ROI)
#
#     gc()
#
#
#     #// So up to now we have data_norm and H for each ROI (passed to each core) therefore we need to wrap them inside
#     #   a list to return the list as a result of the parLapply function:
#     #cat("\nFinished processing of ROI ", iROI)
#
#     #list(histogram = H, normalizedData = data_norm)
#     cat("\n")
#
#
#
#   }
#
#
#   cat("\nFuzzy binning finished with duration of",  (proc.time() - tic)[3] / 60, "min")
#   cat("\nTotal memory usage = ", mem_used() / (10**9), "GB")
#
#   #-------------------------------
