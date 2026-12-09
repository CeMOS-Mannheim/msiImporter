#' Extracts and removes specific regions form an MSI dataset
#'
#' This function extract the regions from the .mis file and return a matrix holding xmax, xmin, ymax and ymin for each region.
#' It has many dependencies on "XML" package
#'
#' @param misPath      The path to the .mis file.
#'
#' @param imzmlPath    The .imzML file path. If NA, the MSI coordinates will be automatically generated based on the rtaster information
#' available in the .mis file. Note that supplying this file will produce more accurate results.
#'
#'
#' @param plotRegions      Logical to plot the generated region points.
#'
#' @param plotWhich     A vector or string specifying which region to plot (by region number or name). If not specified all regions points will be plotetd.
#'
#' @param xyGridUser    An optional data.frame containing the x, y coordinates of the spectra as columns. It comes into action when
#' \code{imzmlPath} is not specified. If not specified, the xyGrid will be generated automatically.
#'
#' @param includeManualRegions: A logical whether to include the manually drawn regions (with node name "ROI"). If toggled
#' to \code{FALSE} (default) only measurement areas (with node name "Arae") are extracted.
#'
#' @return returns a list of four objects; a dataframe summarizing the min/max coordinates of the regions, a matrix of all points coordinates contained
#' within each region, a matrix of polygon points defining the borders of each region, a list of spectra indices per region and
#' a list of additional meta data such as the optical-image pixel coordinates to motor-positions transformation matrix and
#' the mis file creation date.
#' The returned object also includes \code{msiToOpticalTransMat} and its inverse,
#' \code{opticalToMsiTransMat}, as 3 by 3 matrices acting on homogeneous column
#' coordinates \code{c(x, y, 1)}. These matrices do not round coordinates;
#' \code{msiToOpticalTransFun} continues to round up using \code{ceiling()}.
#'
#' @export
#'
#'
#'
#'
#' @author Denis Abu Sammour, \email{d.abu-sammour@hs-mannheim.de}
#'
getRegions     = function(misPath, imzmlPath = NA, plotRegions = FALSE, plotWhich = NULL,
                          xyGridUser = NA, includeManualRegions = FALSE) {

      #________________________________________________________________ computation ----


      cat("\n")

      #// read the imzml file if available
      if(!is.na(imzmlPath))
      {

            cat("Parsing imzml file to extract the stored coordinates .. ", "\n")
            #// read the imzML file which is in fact an xml file
            imzmlFile                      = XML::xmlTreeParse(file = imzmlPath) # load the mis xml file

            #// convert it into an R list structure
            imzmlList                      = XML::xmlToList(imzmlFile)

            #// convert it into a character vector to simplify finding the x and y coordinates
            imzmlList                      = unlist(imzmlList)

            #// find the x coordinates stored in that vecotr - below the (+ 1) part is added because the x-coordinate is
            #   encountered directly after the "position x" entry
            xGrid                          = as.numeric(imzmlList[grep(imzmlList, pattern = "position x") + 1])

            #// find the y coordinates stored in that vecotr - below the (+ 1) part is added because the x-coordinate is
            #   encountered directly after the "position y" entry
            yGrid                          = as.numeric(imzmlList[grep(imzmlList, pattern = "position y") + 1 ])


            #// rebuild the grid - used later on
            xyGrid                         = data.frame(x = xGrid, y = yGrid, stringsAsFactors = FALSE)

      }



      #// read the xml (.mis) file
      cat("Parsing .mis file to extract the stored regions .. ", "\n")


      xmlfile                     = XML::xmlTreeParse(file = misPath) # load the mis xml file


      # now convert the xml to data.frame
      xmltop                      = XML::xmlRoot(xmlfile)
      #xmltop                     = XML::xmlSApply(xmltop, function(x) xmlSApply(x, xmlValue))
      #xml_df                     = data.frame(t(xmltop), row.names = NULL)



      # Get nodes at any level(//) called "Area" with attribute name "Name"
      # For more info check http://www.stat.berkeley.edu/~statcur/Workshop2/Presentations/XML.pdf

      nodes        = suppressWarnings(XML::getNodeSet(xmltop, "//Area[@Name]"))
      # I keep getting the following warning which I suppress for now

      #In structure(x$children, class = "XMLNodeList") :
      #Calling 'structure(NULL, *)' is deprecated, as NULL cannot have attributes.
      #Consider 'structure(list(), *)' instead.



      if(includeManualRegions)
      {
            nodes  = suppressWarnings(c(nodes, XML::getNodeSet(xmltop, "//ROI[@Name]")))
      }


      nodes_values = lapply(nodes, function(x) XML::xmlSApply(x, XML::xmlValue)) # get the nodes content (points)
      nodes_attr   = lapply(nodes, XML::xmlAttrs)                           # get the attributes to get the Area Name
      nodes_tp     = suppressWarnings(lapply(XML::getNodeSet(xmltop, "//TeachPoint"), XML::xmlValue))
      nodes_raster = suppressWarnings(lapply(XML::getNodeSet(xmltop, "//Raster"), XML::xmlValue))


      # now we need to extract the useful info; teaching points, Raster, regions and corresponding points
      # Teaching points:
      tp1        = nodes_tp[[1]]
      tp2        = nodes_tp[[2]]
      tp3        = nodes_tp[[3]]

      tp1_pix    = as.numeric(unlist(strsplit(unlist(strsplit(tp1, split = ";"))[1], split = ",")))
      tp1_motor  = as.numeric(unlist(strsplit(unlist(strsplit(tp1, split = ";"))[2], split = ",")))

      tp2_pix   = as.numeric(unlist(strsplit(unlist(strsplit(tp2, split = ";"))[1], split = ",")))
      tp2_motor = as.numeric(unlist(strsplit(unlist(strsplit(tp2, split = ";"))[2], split = ",")))

      tp3_pix   = as.numeric(unlist(strsplit(unlist(strsplit(tp3, split = ";"))[1], split = ",")))
      tp3_motor = as.numeric(unlist(strsplit(unlist(strsplit(tp3, split = ";"))[2], split = ",")))



      # Transformation matrix between optical image pixels and motor positions:
      # We need to find the transformation matrix from the 3 teaching points which represent corresponding points
      # in Optical Image pixel coordinates and motor position coordinates: T * A = B
      #
      # |m1 m2 t1| |x|   |x'|       |X1 y1 1  0  0  0| |m1|     |x1'|
      # |m3 m4 t2| |y| = |y'|  =>   |0  0  0  x1 y1 1| |m2|     |y1'|
      # |0  0  1 | |1|   |1 |       |x2 y2 1  0  0  0| |t1|     |x2'|
      #                             |0  0  0  x2 y2 1| |m3|  =  |y2'|
      #                             |x3 y3 1  0  0  0| |m4|     |x3'|
      #                             |0  0  0  x3 y3 1| |t2|     |y3'|

      cat("Creating the transformation matrix .. ", "\n")

      A = rbind(c(tp1_pix[1], tp1_pix[2], 1, 0, 0, 0),
                c(0, 0, 0, tp1_pix[1], tp1_pix[2], 1),
                c(tp2_pix[1], tp2_pix[2], 1, 0, 0, 0),
                c(0, 0, 0, tp2_pix[1], tp2_pix[2], 1),
                c(tp3_pix[1], tp3_pix[2], 1, 0, 0, 0),
                c(0, 0, 0, tp3_pix[1], tp3_pix[2], 1))

      B = rbind(tp1_motor[1],
                tp1_motor[2],
                tp2_motor[1],
                tp2_motor[2],
                tp3_motor[1],
                tp3_motor[2])

      sol = solve(A,B)

      opticalToMotorTransMat = rbind(c(sol[1], sol[2], sol[3]),
                                     c(sol[4], sol[5], sol[6]),
                                     c(     0,      0,      1))




      # Raster (offset value)
      regionsRaster        = sapply(nodes_raster, FUN = function(x) {as.numeric(unlist(strsplit(x, split = ","))[1])})
      minRaster            = min(regionsRaster)


      if(includeManualRegions) # will be removed in future versions
      {
            #// Append nodes_raster with the minimal raster step size to match the length of nodes because when drawing
            #   ROIs in FlexImaging the new areas are generated without specifying the raster nodes in the mis file

            #nodes_raster = c(nodes_raster, rep(list(paste0(as.character(minRaster), ",", as.character(minRaster))),
            #                                   length(nodes) - length(nodes_raster)))

      }




      scils.lab = F # experimental

      if(scils.lab) # if the imzml file was generated by Scils.lab software - currently not in use
      {
            # //When the imzml files are generated by Scils, the coordinates of the spectra are no longer the same as the ones stored
            # in the mis file. This sections tries to down-scale the coordinates through transformation first afterwhich a simple
            # translation towards the origin in x and y coordinates is done because the scils-coordinates start at position x = 1
            # and y = 1.

            if(is.na(imzmlPath))
            {
                  stop("imzML file must be supplied to this function if it was created using Scils.lab software")
            }

            #// find all polygon points for all areas in the mis file

            for (ipoly in 1 : length(nodes_values))
            {
                  if (ipoly == 1)
                  {
                        num_points    = length(nodes_values[[ipoly]])
                        xyPoly        = sapply(as.data.frame(strsplit(nodes_values[[ipoly]][3:num_points], split = ","),
                                                             stringsAsFactors = FALSE), as.numeric)
                  } else
                  {
                        num_points    = length(nodes_values[[ipoly]])
                        xyPoly        = cbind(xyPoly,
                                              sapply(as.data.frame(strsplit(nodes_values[[ipoly]][3:num_points], split = ","),
                                                                   stringsAsFactors = FALSE), as.numeric))
                  }

            }


            #// flip the xyPoly in y-axis by multiplying by -1
            xyPoly[2, ]               = (xyPoly[2, ] * -1) + max(xyPoly[2, ]) + 1

            #// create teaching points for registration - Take the min and max points of mis file polygons
            xMinMis                   = min(xyPoly[1, ])
            xMaxMis                   = max(xyPoly[1, ])
            yMinMis                   = min(xyPoly[2, ])
            yMaxMis                   = max(xyPoly[2, ])


            teachPointsMis            = data.frame(x = c(xMinMis, xMaxMis, xMinMis, xMaxMis),
                                                   y = c(yMinMis, yMaxMis, yMaxMis, yMinMis),
                                                   row.names = c("minX,minY", "maxX,maxY", "minX,maxY", "maxX,minY"))


            #// create teaching points for registration - Take the min and max points of xyGrid extracted from imzml file
            xMinImzml                 = min(xyGrid$x)
            xMaxImzml                 = max(xyGrid$x)
            yMinImzml                 = min(xyGrid$y)
            yMaxImzml                 = max(xyGrid$y)


            teachPointsImzml          = data.frame(x = c(xMinImzml, xMaxImzml, xMinImzml, xMaxImzml),
                                                   y = c(yMinImzml, yMaxImzml, yMaxImzml, yMinImzml),
                                                   row.names = c("minX,minY", "maxX,maxY", "minX,maxY", "maxX,minY"))





            if (FALSE)
            {
                  #// transform the polygon points, which are in optical image coordinates, into the motor positions then to MSI pixels

                  # homogeneous cooridnates
                  teachPointsMis            = t(cbind(teachPointsMis, 1))
                  # transform each point from the optical pixel coord to motor position coord
                  teachPointsMis            = opticalToMotorTransMat %*% as.matrix(teachPointsMis)


                  # From point (0,0) optical pixels which corresponds to point (0,0) in msi pixels find the corresponding motor position
                  # (corresponding to point (0,0)) and then subtract from the motor positions. At the end devide by the raster size (offset)
                  # to get the msi pixels coordinates:
                  zero_motor_point          = opticalToMotorTransMat %*% rbind(0, 0, 1)

                  teachPointsMis            = floor(abs(apply(teachPointsMis, 2, "-", zero_motor_point) / minRaster))

                  teachPointsMis            = data.frame(x = teachPointsMis[1, ],
                                                         y = teachPointsMis[2, ],
                                                         row.names = c("minX,minY", "maxX,maxY", "minX,maxY"))

                  #// Now find the new transformation matrix between the new MSI coordinates to the MSI coordinates stored in the imzml file:

                  # T * A = B
                  #
                  # |m1 m2 t1| |x|   |x'|       |X1 y1 1  0  0  0| |m1|     |x1'|
                  # |m3 m4 t2| |y| = |y'|  =>   |0  0  0  x1 y1 1| |m2|     |y1'|
                  # |0  0  1 | |1|   |1 |       |x2 y2 1  0  0  0| |t1|     |x2'|
                  #                             |0  0  0  x2 y2 1| |m3|  =  |y2'|
                  #                             |x3 y3 1  0  0  0| |m4|     |x3'|
                  #                             |0  0  0  x3 y3 1| |t2|     |y3'|


                  A                         = rbind(c(teachPointsMis$x[1], teachPointsMis$y[1], 1, 0, 0, 0),
                                                    c(0, 0, 0, teachPointsMis$x[1], teachPointsMis$y[1], 1),
                                                    c(teachPointsMis$x[2], teachPointsMis$y[2], 1, 0, 0, 0),
                                                    c(0, 0, 0, teachPointsMis$x[2], teachPointsMis$y[2], 1),
                                                    c(teachPointsMis$x[3], teachPointsMis$y[3], 1, 0, 0, 0),
                                                    c(0, 0, 0, teachPointsMis$x[3], teachPointsMis$y[3], 1))

                  B                         = rbind(teachPointsImzml$x[1],
                                                    teachPointsImzml$y[1],
                                                    teachPointsImzml$x[2],
                                                    teachPointsImzml$y[2],
                                                    teachPointsImzml$x[3],
                                                    teachPointsImzml$x[3])


                  sol                       = solve(A,B)

                  transf_scils              = rbind(c(sol[1], sol[2], sol[3]),
                                                    c(sol[4], sol[5], sol[6]),
                                                    c(     0,      0,      1))


                  #// transform the polygon points stored in the mis file to the coordinates of the imzml_scils file
                  xyPolyTransformed         = (transf_scils %*% rbind(xyPoly, 1) )

                  #xyGridTransformed         = (transf_scils %*% rbind(t(xyGrid), 1) )


                  #// plot stuff

                  plot(xyGrid, pch = 20)
                  points(t(xyPolyTransformed)[ , 1:2], pch = 20, col = "red")


            }





            xyPoly.sp = sp::SpatialPoints(as.data.frame(unname(t(xyPoly))))

            afftrans  = vec2dtransf::AffineTransformation(controlPoints = cbind(teachPointsMis, teachPointsImzml))

            vec2dtransf::calculateParameters(afftrans)

            res = vec2dtransf::applyTransformation(afftrans, xyPoly.sp)

            plot(xyGrid, pch = 20)
            points(res@coords, pch = 20, col = "red")





      }




      areas_points = list()                                                   # to store border points
      areas_coord  = data.frame(ROI_name = character(), xmin = integer(),
                                xmax = integer(), ymin = integer(),
                                ymax = integer(), methodFile = character(),
                                rasterSize = integer(),
                                stringsAsFactors = FALSE)   # to store the (min, max) coordinates of each Roi - each row is for 1 ROI
      pointsIn     = list()                                                   # to store all points within ROI
      polyPoints   = list()                                                   # to store polygon points
      pointsInIndex= list()                                                   # to store points indices within each ROI


      for (i in 1 : length(nodes_values)) {

            current_raster    = ifelse("Raster" %in% names(nodes_values[[i]]),
                                       as.numeric(strsplit(nodes_values[[i]]["Raster"], split = ",")[[1]][1]),
                                       minRaster)

            area_name         = nodes_attr[[i]]["Name"]             # find the area name to which the attribute points
            area_num          = which(sapply(nodes_attr, FUN = function(x) {area_name %in% x}))
            p_idx                = which(names(nodes_values[[i]]) == "Point") # which value is designated as a point

            areas_points[[area_num]] = sapply(as.data.frame(strsplit(nodes_values[[i]][p_idx], split = ","),
                                                            stringsAsFactors = FALSE), as.numeric) # save the points of that slot into their true

            # slots in the output list.
            areas_points[[area_num]] = rbind(areas_points[[area_num]], matrix(1, 1, length(areas_points[[area_num]][1, ]))) # homogeneous coordinates


            # transform each point from the optical pixel coord to motor position coord
            areas_points[[area_num]] = opticalToMotorTransMat %*% as.matrix(areas_points[[area_num]])


            if(!exists("motorToMsiTransMat")) # no need to compute this for every region!

            {

                  # From point (0,0) optical pixels which corresponds to point (0,0) in msi pixels find the corresponding motor position
                  # (corresponding to point (0,0)) and then subtract from the motor positions. At the end devide by the raster size (offset)
                  # to get the msi pixels coordinates:
                  zero_motor_point            = opticalToMotorTransMat %*% rbind(0, 0, 1)




                  scaleTrans                  = cbind(c(1/minRaster, 0, 0),
                                                      c(0, 1/minRaster, 0),
                                                      c(0,0,1))

                  translationTrans            = cbind(c(1, 0, 0),
                                                      c(0, 1, 0),
                                                      (zero_motor_point * c(-1,-1, 1))) # mutiply x and y of zero motor pos by -1
                  # cause we want to subtract



                  #// motor to msi transformation matrix excluding the mirroring
                  motorToMsiTransMat          = (scaleTrans %*% translationTrans)
                  msiToMsiMirrorMat           =  cbind(c(1, 0, 0),
                                                       c(0, -1, 0), # there is a mirroring in the y-axis
                                                       (c(0, 0, 1)))

                  # Compose the inverse transforms from MSI pixels to optical pixels.
                  msiToOpticalTransMat        = solve(opticalToMotorTransMat) %*%
                                                     (solve(motorToMsiTransMat) %*% solve(msiToMsiMirrorMat))
                  opticalToMsiTransMat        = solve(msiToOpticalTransMat)


                  #// to get back to optical image coordinates from msi coordinates
                  # opticalCoords = solve(opticalToMotorTransMat) %*% (solve(motorToMsiTransMat) %*% (solve(msiToMsiMirrorMat) %*% msiCoords))

                  msiToOpticalTransFun        = function(msiCoords)
                  {

                        if(class(msiCoords) != "data.frame" | dim(msiCoords)[2] != 2 )
                        {
                              stop("msiCoords object must be a data.frame object with 2 columns representing x and y coordinates, respectively")
                        }

                        #// convert to homogeneous coordinates
                        msiCoords[ , 3]      = 1
                        msiCoords            = t(msiCoords)


                        opticalCoords        = ceiling(solve(opticalToMotorTransMat) %*%
                                                             (solve(motorToMsiTransMat) %*% (solve(msiToMsiMirrorMat) %*% msiCoords)))


                        opticalCoords        = data.frame(x = opticalCoords[1, ],
                                                          y = opticalCoords[2, ])

                        return(opticalCoords)



                  }


                  #// to get back to the motor position coordinates from msi coordinates
                  # motorCoords = solve(motorToMsiTransMat) %*% (solve(msiToMsiMirrorMat) %*% msiCoords)

                  msiToMotorTransFun        = function(msiCoords)
                  {

                        if(class(msiCoords) != "data.frame" | dim(msiCoords)[2] != 2 )
                        {
                              stop("msiCoords object must be a data.frame object with 2 columns representing x and y coordinates, respectively")
                        }

                        #// convert to homogeneous coordinates
                        msiCoords[ , 3]      = 1
                        msiCoords            = t(msiCoords)


                        motorCoords          = solve(motorToMsiTransMat) %*% (solve(msiToMsiMirrorMat) %*% msiCoords)


                        motorCoords          = data.frame(x = motorCoords[1, ],
                                                          y = motorCoords[2, ])

                        return(motorCoords)



                  }

            }

            areas_points[[area_num]]    = floor(msiToMsiMirrorMat %*% (motorToMsiTransMat %*% areas_points[[area_num]]))

            #areas_points[[area_num]] = floor(abs(apply(areas_points[[area_num]], 2, "-", zero_motor_point) / minRaster))

            areas_coord[area_num, 1]  = area_name
            areas_coord[area_num, 2]  = min(areas_points[[area_num]][1, ])
            areas_coord[area_num, 3]  = max(areas_points[[area_num]][1, ])
            areas_coord[area_num, 4]  = min(areas_points[[area_num]][2, ])
            areas_coord[area_num, 5]  = max(areas_points[[area_num]][2, ])
            areas_coord[area_num, 6]  = ifelse(!is.na(nodes_values[[area_num]]["Method"]),
                                               nodes_values[[area_num]]["Method"],
                                               "Manual")
            areas_coord[area_num, 7]  = current_raster





            #// create a testing gird of coordinates which will be tested for their presence in the polygon - either
            #   create a grid from the .mis file information or read the coordinates from the .imzML file which is done eariler
            #   in the function (see sections above). Note that the later is more precise


            if (identical(imzmlPath, NA) & identical(xyGridUser, NA))
            {

                  xGrid                     = seq(from = areas_coord$xmin[area_num] - 10, to = areas_coord$xmax[area_num] + 10,
                                                  by = current_raster / minRaster)
                  yGrid                     = seq(from = areas_coord$ymin[area_num] - 10, to = areas_coord$ymax[area_num] + 10,
                                                  by = current_raster / minRaster)


                  xyGrid                    = expand.grid(x = xGrid, y = yGrid)

            }

            if (!(identical(xyGridUser, NA)))
            {
                  xyGrid                      = xyGridUser
            }


            if (ncol(areas_points[[area_num]]) >= 3) # this is included because polygrid and other functions generates an error when number of points
            {                                        # is less than 3 points describing a polygon

                  #// the following is not used
                  #require(geoR)
                  #pointsIn[[area_num]]      = polygrid(xgrid = xGrid, ygrid = yGrid, borders = t(areas_points[[area_num]][1:2, ]))

                  pointsInIndex[[area_num]] = sp::point.in.polygon(point.x = xyGrid$x,
                                                                   point.y = xyGrid$y,
                                                                   pol.x = areas_points[[area_num]][1, ],
                                                                   pol.y = areas_points[[area_num]][2, ])

                  pointsInIndex[[area_num]] = which(pointsInIndex[[area_num]] != 0)

                  pointsIn[[area_num]]      = xyGrid[pointsInIndex[[area_num]], ]

            }else
            {

                  pointsInIndex[[area_num]] = which(xyGrid$x >= min(areas_points[[area_num]][1, ]) &
                                                          xyGrid$x <= max(areas_points[[area_num]][1, ]) &
                                                          xyGrid$y >= min(areas_points[[area_num]][2, ]) &
                                                          xyGrid$y <= max(areas_points[[area_num]][2, ]))

                  pointsIn[[area_num]]      = xyGrid[pointsInIndex[[area_num]], ]

            }


            #// polygon points
            polyPoints[[area_num]]             = data.frame(x = areas_points[[area_num]][1, ],
                                                            y = areas_points[[area_num]][2, ])

            names(pointsIn)[area_num]          = area_name
            names(polyPoints)[area_num]        = area_name
            names(pointsInIndex)[area_num]     = area_name

      }



      #________________________________________________________________ plotting ----

      if (plotRegions) # plot the rois to see how they look like
      {

            colvec <- rainbow(length(pointsIn))

            plot(x = seq(min(areas_coord$xmin) - 50, max(areas_coord$xmax) + 50, by = 1), # initialize the plot
                 y = seq(min(areas_coord$ymin) - 50, max(areas_coord$ymax) + 50,
                         length.out = length(seq(min(areas_coord$xmin) - 50, max(areas_coord$xmax) + 50, by = 1))),
                 type = "n", xlab = "", ylab = "",
                 ylim = rev(range(seq(min(areas_coord$ymin) - 50, max(areas_coord$ymax) + 50, # reversed in y-direction
                                      length.out = length(seq(min(areas_coord$xmin) - 50, max(areas_coord$xmax) + 50, by = 1))))),
                 main = "Extracted regions")


            if (is.null(plotWhich)) # if the plotWhich is not specified plot all ROIs
            {


                  for (iplot in 1 : length(pointsIn))
                  {

                        if (any(is.na(pointsIn[[iplot]]))) {next} # If there are no points then skip


                        # plot the points:
                        #points(pointsIn[[iplot]], cex = 0.5)
                        lines(polyPoints[[iplot]], col = colvec[iplot])


                        text(x = mean(pointsIn[[iplot]]$x), y = max(pointsIn[[iplot]]$y) + 7,
                             labels = names(pointsIn)[iplot], col = colvec[iplot], cex = 0.8)

                  }

            } else  # if the plotWhich was specified plot the required ROIs
            {

                  for (iplot in plotWhich)
                  {
                        # plot the points:
                        #points(pointsIn[[iplot]], cex = 0.5)
                        lines(polyPoints[[iplot]], col = colvec[iplot])

                        text(x = mean(pointsIn[[iplot]]$x), y = max(pointsIn[[iplot]]$y) + 7,
                             labels = names(pointsIn)[iplot], col = colvec[iplot], cex = 0.8)

                  }


            }


      }





      cat("regions dimensions extraction finished.", "\n")

      # return the msi pixel coordinates in a matrix where each row is for 1 area: ----
      return(regions(coordsSummary = areas_coord,
                     spectraCoords = pointsIn,
                     regionsPolygonPoints = polyPoints,
                     spectraIndices = pointsInIndex,
                     acqTime = file.info(misPath)$ctime,
                     opticalToMotorTransMat = opticalToMotorTransMat,
                     motorToMsiTransMat = motorToMsiTransMat,
                     msiToMsiMirrorMat = msiToMsiMirrorMat,
                     msiToOpticalTransFun = msiToOpticalTransFun,
                     msiToMotorTransFun = msiToMotorTransFun,
                     msiToOpticalTransMat = msiToOpticalTransMat,
                     opticalToMsiTransMat = opticalToMsiTransMat))

}
