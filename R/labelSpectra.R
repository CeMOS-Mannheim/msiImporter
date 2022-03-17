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

labelSpectra <- function(dataList, regions = NULL, labelName = NULL, spectraLabels = NULL) {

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
                  MALDIquant::metaData(dataList[[ii]])$regionLabel <- NA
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

            if(length(spectraLabels) != length(dataList)){
                  stop("'spectraLabels' is not the same length as the number of ",
                       "spectra in 'dataList'.\n")
            }


            for (ii in 1:length(dataList)){

                  dataList[[ii]]@metaData[[labelName]] <- spectraLabels[ii]

            }


            return(dataList)

      }



}
