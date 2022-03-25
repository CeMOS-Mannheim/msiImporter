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


