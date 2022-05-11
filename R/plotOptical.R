#' Superimpose MSI pixels on an optical plot
#'
#' This functions plots MSI measurement locations (pixels) on top of the
#' corresponding (reference) optical image for visual inspection.
#'
#' @param imagePath  a character, path to the optical image. If image is > 10 MB
#' consider resizing to jpeg for effeciency.
#' @param regions a `regions` object, see `?getRegions`.
#' @param raster logical, whether to plot the laser point raster.
#' @param regionNames logical, whether to include regions names.
#' @param regionBorders logical, whether to plot regions outer borders.
#' @param col character, the color to be used for borders.
#' @param lwd a numeric, line width of borders.
#' @param point.cex a numeric, the size of the points for the raster.
#' @param alpha a fraction, alpha chanel for the raste points.
#' @param label.cex a numeric, the size of the region label text.
#' @param xlim a numeric vector specifying `xlim` in msi coordinates.
#' @param ylim a numeric vector specifying `ylim` in msi coordinates.
#' @param ... ignored.
#'
#'
#' @return
#' plots a `raster` image.
#'
#' @export
#'
#' @author Denis Abu Sammour, \email{d.abu-sammour@hs-mannheim.de}
#'


plotOptical <- function(imagePath, regions,
                        raster = TRUE,
                        regionNames = TRUE,
                        regionBorders = TRUE,
                        col = "black",
                        lwd = 2,
                        point.cex = 0.1,
                        alpha = 0.1,
                        label.cex = 1,
                        xlim = NULL,
                        ylim = NULL,
                        ...){

      if(length(regions$coordsSummary$ROI_name) > 1 & length(col) == 1){
            col <- rep(col, length(regions$coordsSummary$ROI_name))
      }

      if(length(col) > 1){
            if(length(col) != length(regions$coordsSummary$ROI_name)){
                  stop("length of 'col' does not equal the number of regions.\n")
            }

      }

      if(!file.exists(imagePath)){
            stop("image file does not exist!\n")
      }

      # check
      fs <- file.size(imagePath) / (1024**2) # file size in MB
      if(fs > 10){
            warning(paste0("Image file size is ", fs, " MB. If it is a tiff file, consider converting ",
                           "to jpeg. \n"))
      }

      # read image
      # img <- EBImage::readImage(files = imagePath,
      #                           all = FALSE)
      #
      # EBImage::display(x = img, method = "raster", ...)

      img <- magick::image_read(imagePath)
      img <- as.raster(img)
      img <- img[nrow(img):1, ]

      # specify xlim
      if(!is.null(xlim)){
            xlim <- sort(xlim)

            msiXmin <- data.frame(x = xlim[1], y = min(regions$coordsSummary$ymin))
            msiXmax <- data.frame(x = xlim[2], y = max(regions$coordsSummary$ymax))

            # transofrm
            opticalXmin <- regions$msiToOpticalTransFun(msiXmin)
            opticalXmax <- regions$msiToOpticalTransFun(msiXmax)

            opticalXlim <- c(opticalXmin$x, opticalXmax$x)

      } else{
            opticalXlim <- c(0, ncol(img))
      }

      # specify ylim
      if(!is.null(ylim)){
            ylim <- sort(ylim)

            msiYmin <- data.frame(x = min(regions$coordsSummary$xmin), y = ylim[1])
            msiYmax <- data.frame(x = max(regions$coordsSummary$xmax), y = ylim[2])

            # transofrm
            opticalYmin <- regions$msiToOpticalTransFun(msiYmin)
            opticalYmax <- regions$msiToOpticalTransFun(msiYmax)

            opticalYlim <- c(opticalYmin$y, opticalYmax$y)

      } else{
            opticalYlim <- c(0, nrow(img))
      }



      plot(img, xlim = opticalXlim, ylim = opticalYlim)


      for(i in 1:length(regions$coordsSummary$ROI_name)){

            newCoords <- regions$msiToOpticalTransFun(regions$spectraCoords[[i]])


            if(raster){
                  points(newCoords,
                         pch = 1, col = rgb(1,0,0,alpha), cex = point.cex)
            }

            if(regionBorders){
                  regionPolygon <- regions$msiToOpticalTransFun(regions$regionsPolygonPoints[[i]])
                  lines(regionPolygon, col = col[i], lwd = lwd)
            }

            if(regionNames){
                  text(x = mean(newCoords$x), y = min(newCoords$y)-200,
                       labels = regions$coordsSummary$ROI_name[i], cex = label.cex)
            }

      }

}


