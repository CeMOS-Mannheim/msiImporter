#' Extract region labels
#'
#' This functions extracts the `regionLabel` tags from each spectrum and outputs a corresponding labelling vector
#' which is useful for supervised analysis. Note that `labelSpectra` should be called beforehand to apply the
#' region tags.
#'
#' @param dataList a list of `MassPeaks` (could be also `MassSpectrum`) objects previously tagged
#' with their respective regions, see `?labelSpectra`.
#'
#' @return returns a character vector holding the region tags of spectra i.e. the region
#' each spectrum belongs to.
#'
#' @export
#'
#' @author Denis Abu Sammour, \email{d.abu-sammour@hs-mannheim.de}
#'
#'

extractRegionLabels <- function(dataList) {


      tmp <- lapply(dataList, FUN = function(i){
            MALDIquant::metaData(i)$regionLabel
      })

      tmp <- unlist(tmp, use.names = FALSE)

      if(all(is.na(tmp))){
            warning("The dataList seems not contain any region labelling, consider calling 'labelSpectra' beforhand. \n")
      }

      return(tmp)

}
