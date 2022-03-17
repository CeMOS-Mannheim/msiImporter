#' Extract region labels
#'
#' This functions extracts the `regionLabel` tags (default) or any other custom tag
#' from each spectrum and outputs a corresponding labelling vector
#' which is useful for supervised analysis. Note that `labelSpectra` should be called beforehand to apply the
#' region tags.
#'
#' @param dataList a list of `MassPeaks` (could be also `MassSpectrum`) objects previously tagged
#' with their respective regions, see `?labelSpectra`.
#' @param labelName a character specifying a specific label contained in the `metaData` slot
#' of a `MassPeaks` object.
#'
#' @return returns a character vector holding the region tags of spectra i.e. the region
#' each spectrum belongs to. If `labelName` is provided, then these labels will be
#' extracted provided that this label already exists.
#'
#' @export
#'
#' @author Denis Abu Sammour, \email{d.abu-sammour@hs-mannheim.de}
#'
#'

extractRegionLabels <- function(dataList, labelName = NULL) {


      if(is.null(labelName)){

            tmp <- lapply(dataList, FUN = function(i){
                  MALDIquant::metaData(i)$regionLabel
            })

            tmp <- unlist(tmp, use.names = FALSE)

            if(all(is.na(tmp))){
                  warning("The dataList seems not contain any region labelling, consider calling 'labelSpectra' beforhand. \n")
            }

            return(tmp)

      } else{

            if(length(labelName) != 1){
                  stop("'labelName' must have a length of 1.\n")
            }

            tmp <- lapply(dataList, FUN = function(i){
                  i@metaData[[labelName]]
            })

            tmp <- unlist(tmp, use.names = FALSE)

            if(all(is.na(tmp))){
                  warning("The dataList seems not contain any region labelling, consider calling 'labelSpectra' beforhand. \n")
            }

            return(tmp)


      }


}
