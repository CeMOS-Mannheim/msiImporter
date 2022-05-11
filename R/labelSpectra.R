#' Label spectra based on their regions
#'
#' This functions add a tag on each spectrum in the list of `MassPeaks/MassSpectrum` objects
#' which describes which region this spectrum belongs to according to the file `regions` object.
#'
#' @param dataList a list of `MassPeaks` (could be also `MassSpectrum`) objects to be labelled.
#' @param regions a `regions` object, see `?getRegions`.
#' @param labelName a character of length one specifying the name of the label to be used.
#' Ignored if `regions` is given.
#' @param spectraLabels a character vector of length equal to the length of `dataList` specifying
#' pixel (spectra) individual labels. Ignored if `regions` is given.
#' @param idx an integer vector, the individual indices of the spectra (pixels) to be labelled with
#' `labelName`. Must have equal length as `spectraLabels`.
#'
#' @return returns a list of `MassPeaks` objects (see `MALDIquant` documentation) labelled with the
#' respective regions which could be extracted with `MALDIquant::metaData(datalist[[spectrumIdx]])$regionLabel`.
#' If `labelName` and `spectraLabels` were used, then labels will be stored in
#' `MALDIquant::metaData(datalist[[spectrumIdx]])$labelName`.
#'
#' @export
#'
#' @author Denis Abu Sammour, \email{d.abu-sammour@hs-mannheim.de}
#'
#'

labelSpectra <- function(dataList, regions = NULL, labelName = NULL, spectraLabels = NULL, idx = NULL) {

      if(is.null(regions) & is.null(labelName) & is.null(spectraLabels)){
            stop("either 'regions' or 'labelName' and 'spectraLabels' have to be provided.\n")
      }


      if(!is.null(regions)){

            if(!is.null(spectraLabels)){
                  warning("'regions' and 'spectraLabels' were both provided. spectraLabels will be ignored. ",
                          "Please provide either regions or spectraLabels.\n")
            }

            # initialize spectraLabels
            for (ii in 1:length(dataList)){

                  if(is.null(dataList[[ii]]@metaData$regionLabel))
                        MALDIquant::metaData(dataList[[ii]])$regionLabel <- "unlabelled"
            }

            for (iregion in names(regions$spectraIndices)) {

                  for (ispectrum in regions$spectraIndices[[iregion]]){
                        MALDIquant::metaData(dataList[[ispectrum]])$regionLabel <- iregion
                  }

            }

            return(dataList)

      }

      if(!is.null(spectraLabels)){

            if(is.null(labelName)){
                  stop("'labelName' is not provided.\n")
            }

            if(length(labelName) != 1){
                  stop("'labelName' must have a length of 1.\n")
            }

            if(is.null(idx)){
                  if(length(spectraLabels) != length(dataList)){
                        stop("'spectraLabels' is not the same length as the number of ",
                             "spectra in 'dataList'.\n")
                  }
                  idx <- seq_along(dataList)
            }



            if(!is.null(idx)){
                  if(any(!(idx %in% seq_along(dataList)))){
                        stop("idx contains elements that are outside of dataList.\n")
                  }

                  if(length(idx) != length(spectraLabels)){
                        stop("length of idx is not equal to length of spectraLabels.\n")
                  }
            }

            # initialize spectraLabels
            for (ii in 1:length(dataList)){

                  if(is.null(dataList[[ii]]@metaData[[labelName]]))
                        dataList[[ii]]@metaData[[labelName]] <- "unlabelled"
            }

            for (ii in seq_along(idx)){

                  dataList[[idx[ii]]]@metaData[[labelName]] <- spectraLabels[ii]

            }


            return(dataList)

      }



}
