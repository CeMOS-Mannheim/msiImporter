## Classes
##
## Under the hood, moleculaR relies on MALDIquant and MALDIquantForeign,
## For more info please check the documentation
## the respective packages.
##
##

# to document this -> https://r-pkgs.org/man.html#man-functions


#' regions Class Constructor
#'
#' This constructs a 'regions' object which holds measurement region information
#' stored in the Bruker `.mis` file. This constructor is only used internally,
#' it is called by `msiImporter::getRegions`.
#'
#' @param coordsSummary a dataframe holding summary information of the regions in the `mis` file.
#' @param spectraCoords  a named list holding the x,y-coordinates of pixels per region.
#' @param regionsPolygonPoints   a named list holding the x,y-coordinates of the polygonal points
#' specifying the bounderies of each region.
#' @param spectraIndices a named list holding the indecis of all spectra belonging to each region.
#' @param acqTime  acquisition time of the dataset as specified in the `.mis` file.
#' @param opticalToMotorTransMat   the respective optical to motor positions transformation matrix.
#' @param motorToMsiTransMat the respective motor to msi transformation matrix.
#' @param msiToMsiMirrorMat  the mirroring transformation matrix.
#' @param msiToOpticalTransFun   the respective msi to optical transformation function.
#' @param msiToMotorTransFun   the respective msi to motor positions transformation function.
#' @param msiToOpticalTransMat A 3 by 3 matrix mapping homogeneous MSI pixel
#' coordinates \code{c(x, y, 1)} to optical pixel coordinates without rounding.
#' Defaults to the composition of the inverse component transformations.
#' @param opticalToMsiTransMat The inverse of \code{msiToOpticalTransMat}, mapping
#' homogeneous optical pixel coordinates to MSI pixel coordinates without rounding.
#'
#' @return
#' An S3 object 'regions' with slots identical to the input parameters.
#'
#' @export
#'

regions <- function(coordsSummary,
                    spectraCoords,
                    regionsPolygonPoints,
                    spectraIndices,
                    acqTime,
                    opticalToMotorTransMat,
                    motorToMsiTransMat,
                    msiToMsiMirrorMat,
                    msiToOpticalTransFun,
                    msiToMotorTransFun,
                    msiToOpticalTransMat = solve(opticalToMotorTransMat) %*%
                          (solve(motorToMsiTransMat) %*% solve(msiToMsiMirrorMat)),
                    opticalToMsiTransMat = solve(msiToOpticalTransMat)) {

      # definition
      obj <- list(coordsSummary = coordsSummary,
                  spectraCoords = spectraCoords,
                  regionsPolygonPoints = regionsPolygonPoints,
                  spectraIndices = spectraIndices,
                  acqTime = acqTime,
                  opticalToMotorTransMat = opticalToMotorTransMat,
                  motorToMsiTransMat = motorToMsiTransMat,
                  msiToMsiMirrorMat = msiToMsiMirrorMat,
                  msiToOpticalTransFun = msiToOpticalTransFun,
                  msiToMotorTransFun = msiToMotorTransFun,
                  msiToOpticalTransMat = msiToOpticalTransMat,
                  opticalToMsiTransMat = opticalToMsiTransMat)

      # integrity checks



      class(obj) <- "regions"

      return(obj)

}


#' @export
print.regions <- function(obj) {

      cat("S3 object 'regions' holding measurement regions data stored in the .mis file. \n ")
      print(obj$coordsSummary)
      cat("\n")

}

#' #' *export
#' plot.fwhm <- function(obj, ...) {
#'
#'    r = range(obj$peaks)
#'    qp = seq(r[1], r[2])
#'    plot(x = obj$peaks, y = obj$fwhmVals,
#'         main = "Estimated fwhm(m/z)", xlab = "m/z (Da)", ylab = "fwhm", ...)
#'    lines(x = qp, y = getFwhm(obj, qp), col = "green", lwd = 2)
#'
#' }

