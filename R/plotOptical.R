#' Superimpose MSI pixels on an optical plot
#'
#' This functions plots MSI measurement locations (pixels) on top of the
#' corresponding (reference) optical image for visual inspection.
#'
#' @param imagePath  a character, path to the optical image. If image is > 10 MB
#' consider resizing to jpeg for effeciency.
#' @param coords an optional data frame of spatial coordinates to be plotted on the optical image. 
#' Can also be a list of coordinates. 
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


plotOptical <- function(imagePath, 
                        regions,
                        coords = NULL,
                        raster = FALSE,
                        regionNames = TRUE,
                        regionBorders = TRUE,
                        border.col = "black",
                        point.col = "red",
                        lwd = 2,
                        point.cex = 0.1,
                        alpha = 0.1,
                        label.cex = 1,
                        xlim = NULL,
                        ylim = NULL,
                        ...){
  
  # if(length(border.col) > 1){
  #   if(length(border.col) != length(regions$coordsSummary$ROI_name)){
  #     stop("length of 'border.col' does not equal the number of regions.\n")
  #   }
  #   
  # }
  
  # if(length(point.col) > 1){
  #   if(length(point.col) != length(regions$coordsSummary$ROI_name)){
  #     stop("length of 'point.col' does not equal the number of regions.\n")
  #   }
  #   
  # }
  
  # if(length(regions$coordsSummary$ROI_name) > 1 & length(border.col) == 1){
  #   border.col <- col2rgb(rep(border.col, length(regions$coordsSummary$ROI_name)), TRUE) / 255
  # }
  # 
  

  border.col <- col2rgb(border.col, TRUE) / 255
  border.col <- apply(border.col, 2, FUN = function(x){
    rgb(red = x[1], 
        green = x[2], 
        blue = x[3], 
        alpha = alpha, 
        maxColorValue = 1)
  })
  
  
  # if(length(regions$coordsSummary$ROI_name) > 1 & length(point.col) == 1){
  #   point.col <- col2rgb(rep(point.col, length(regions$coordsSummary$ROI_name)), TRUE) / 255
  # }
  
  point.col <- col2rgb(point.col, TRUE) / 255
  point.col <- apply(point.col, 2, FUN = function(x){
    rgb(red = x[1], 
        green = x[2], 
        blue = x[3], 
        alpha = alpha, 
        maxColorValue = 1)
  })
  
  
  if(!file.exists(imagePath)){
    stop("image file does not exist!\n")
  }
  
  # check
  fs <- file.size(imagePath) / (1024**2) # file size in MB
  if(fs > 10){
    warning(paste0("Image file size is ", fs, " MB. If it is a tiff file, consider converting ",
                   "to jpeg. \n"))
  }
  
  # if(!is.null(coords)){
  # 
  #  if(is.list(coords)){
  #    if(length(coords != length(point.col)))
  #      warning("coords is a list containing several classes")
  #  }
  # 
  # }

  
  
  # read image
  # img <- EBImage::readImage(files = imagePath,
  #                           all = FALSE)
  #
  # EBImage::display(x = img, method = "raster", ...)
  
  img <- magick::image_read(imagePath)
  img <- as.raster(img)
  img <- img[nrow(img):1, ]
  cat("image dimensions = ", dim(img), "\n")
  
  # specify xlim
  if(!is.null(xlim)){
    xlim <- sort(xlim)
    
    msiXmin <- data.frame(x = xlim[1], y = min(regions$coordsSummary$ymin))
    msiXmax <- data.frame(x = xlim[2], y = max(regions$coordsSummary$ymax))
    
    # transofrm
    opticalXmin <- regions$msiToOpticalTransFun(msiXmin)
    opticalXmax <- regions$msiToOpticalTransFun(msiXmax)
    
    opticalXlim <- c(opticalXmin$x, opticalXmax$x)
    
    #cat("optical pixel xlim = ", opticalXlim, "\n")
    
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
    
    #cat("optical pixel ylim = ", opticalYlim, "\n")
    
  } else{
    opticalYlim <- c(0, nrow(img))
  }
  
  
  
  plot(img, xlim = opticalXlim, ylim = rev(opticalYlim))
  
  if(!is.null(coords)){
    
    if(is.list(coords)){

      for(icoords in 1 : length(coords)){
        newCustomCoords <- regions$msiToOpticalTransFun(coords[[icoords]])
        points(newCustomCoords,
               pch = 19, col = point.col[icoords], cex = point.cex)
      }
      
    } else {
      
      if(!is.data.frame(coords)){
        stop("coords must be either a list or a data frame.\n")
      }
      
      if(ncol(coords) != 2){
             stop("coords must have 2 columns.\n")
           }
      
      newCustomCoords <- regions$msiToOpticalTransFun(coords)
      points(newCustomCoords,
             pch = 19, col = point.col, cex = point.cex)
      
          }
   
  }
  
  
  
  for(i in 1:length(regions$coordsSummary$ROI_name)){
    
    
    
    newRegCoords <- regions$msiToOpticalTransFun(regions$spectraCoords[[i]])
    
    
    if(raster){
      points(newRegCoords,
             pch = 19, col = point.col[i], cex = point.cex)
    }
    
    if(regionBorders){
      regionPolygon <- regions$msiToOpticalTransFun(regions$regionsPolygonPoints[[i]])
      lines(regionPolygon, col = border.col[i], lwd = lwd)
    }
    
    if(regionNames){
      text(x = mean(newRegCoords$x), y = min(newRegCoords$y)-200,
           labels = regions$coordsSummary$ROI_name[i], cex = label.cex)
    }
    
  }
  
}


