#' Bin peaks with equal bin sizes
#'
#' This functions bins lists of `MassPeaks` objects into equally sized bins for subsequent
#' batch/multivariate analysis. This is experimental.
#'
#' @param l a list of `MassPeaks` objects to be binned.
#' @param breakpoints a vector, identical to `vec` argument of `?findInterval` function.
#'
#' @return returns a list of `MassPeaks` objects (see `MALDIquant` documentation) with equally
#' sized bins as provided by the argument `vec`. For every bin, the mean of all masses
#' that fall within the same bin is computed which is then taken as the center of
#' the bin. The same is applied to the corresponding intensities, SNRs and fwhm values.
#'
#' @export
#'
#' @author Denis Abu Sammour, \email{d.abu-sammour@hs-mannheim.de}
#'


binPeaksEqually <- function(l, breakpoints){

      if(MALDIquant::isMassPeaks(l)){
            return(.doBinning(l, breakpoints))
      }

      if(MALDIquant::isMassPeaksList(l)){

            return(lapply(l, .doBinning, breakpoints = breakpoints))

      }

      stop("l is not an object of type 'MassPeaks' or a list thereof. \n")

}

.doBinning <- function(l, breakpoints = seq(min(l@mass), max(l@mass), 0.5)){

      stopifnot(MALDIquant::isMassPeaks(l))

      fwhmAvailable <- !is.null(l@metaData$fwhm)

      # find intervals
      idx <- findInterval(x = l@mass, vec = breakpoints, rightmost.closed = TRUE)

      #split
      .mass <- split(x = l@mass, f = idx, drop = TRUE)
      .ints <- split(x = l@intensity, f = idx, drop = TRUE)
      .snr <- split(x = l@snr, f = idx, drop = TRUE)


      # combine
      .mass <- unname(sapply(.mass, mean, USE.NAMES = FALSE))
      .ints <- unname(sapply(.ints, mean, USE.NAMES = FALSE))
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
