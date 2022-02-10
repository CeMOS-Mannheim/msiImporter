#' Label spectra based on their regions
#'
#' This functions add a tag on each spectrum in the list of `MassPeaks/MassSpectrum` objects
#' which describes which region this spectrum belongs to according to the file `regions` object.
#'
#' @param dataList a list of `MassPeaks` (could be also `MassSpectrum`) objects to be labelled.
#' @param regions a `regions` object, see `?getRegions`.
#'
#' @return returns a list of `MassPeaks` objects (see `MALDIquant` documentation) labelled with the
#' respective regions. These could be extracted with `MALDIquant::metaData(datalist[[spectrumIdx]])$regionLabel`.
#'
#' @export
#'
#' @author Denis Abu Sammour, \email{d.abu-sammour@hs-mannheim.de}
#'
#'

labelSpectra <- function(dataList, regions) {

      # initialize labels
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
