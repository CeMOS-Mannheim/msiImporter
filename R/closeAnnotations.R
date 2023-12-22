#' Fixes non-closed polygonal annotations
#'
#' **This is an incomplete and non tested function**
#'
#' This function i)reads the xml file associated with ImageScope software (which
#' contains annotation information), ii) checks for any open polygons (non-closed;
#' fragmented; end-point != start-point) and iii) tries to close them by stitching
#' the polygonal fragments automatically. It writes the fixed polygonal annotations
#' into a new xml annotation file.
#'
#'
#' @param annotationPath    The path to the .xml annotation file associated with
#' the .svs ImageScope format.
#'
#' @param outputPath The path to the newly generated annotation file. When absent,
#' the output file will be written to the parent directory of `annotationPath`.
#'
#' @param validate    A logical, whether to validate the corrections made by
#' plotting them.
#'
#'
#' @return writes back a new mis file with the transformed annotations added.
#'
#' @export
#'
#'
#'
#' @author Denis Abu Sammour, \email{d.abu-sammour@hs-mannheim.de}
#'
#'

closeAnnotations <- function(annotationPath,
                             outputPath = NULL,
                             validate = TRUE){

      if(is.null(outputPath)){
            outputPath <- file.path(dirname(annotationPath),
                                    paste0("Edited_by_closeAnnotations_", basename(annotationPath)))

            if(file.exists(outputPath)){
                  warning("Another file with the same path as 'outputPath' already exists,
              it will be overwritten! \n")
            }
      }


      #read annotation xml
      AnnotationData <- xml2::read_xml(annotationPath)
      rootNode <- xml2::xml_root(AnnotationData)

      if(!("MicronsPerPixel" %in% names(xml2::xml_attrs(rootNode)))){
            stop("the specified `annotationPath` file does not seem to be the one
         associated with ImageScope!\n")
      }

      # Find all nodes named 'Annotation' directly under the root node
      annotationNodes <- xml2::xml_children(rootNode)


      # loop through the annotations layer
      for(iAnnotation in 1 : length(annotationNodes)){

            cat("Annotation-", iAnnotation, "\n")

            currentAnnotationNode <- annotationNodes[[iAnnotation]]

            annotationAttrib <- xml2::xml_attrs(currentAnnotationNode)

            regionNodes <- xml2::xml_find_all(x = currentAnnotationNode, ".//Region")


            # Loop through each 'Region' node
            regionPolygons <- vector("list", length(regionNodes))

            if(length(regionPolygons) == 0)
                  next

            for (iregion in 1:length(regionNodes)) {

                  # Get Id for each region
                  regAttrib <- xml2::xml_attrs(regionNodes[[iregion]])

                  if(annotationAttrib["Name"] == ""){
                        annotationAttrib["Name"] <- "NoName"
                  }
                  names(regionPolygons)[iregion] <- paste0(annotationAttrib["Name"], "-",regAttrib["Id"])

                  # get Vertices
                  verticesNode <- xml2::xml_find_first(regionNodes[[iregion]], ".//Vertices")

                  # Extract 'Vertex' nodes within 'Vertices'
                  vertexNodes <- xml2::xml_find_all(verticesNode, ".//Vertex")

                  # Extract 'X' and 'Y' coordinates from each 'Vertex'
                  vertexData <- lapply(vertexNodes, function(ivertex) {

                        tmp <- unlist(xml2::xml_attrs(ivertex))

                        data.frame(X = as.numeric(tmp["X"]), Y = as.numeric(tmp["Y"]))
                  })

                  # combine data frames
                  regionPolygons[[iregion]] <- do.call(rbind, vertexData)


            }



            # check if open or closed
            isOpen <- sapply(regionPolygons, function(ireg){

                  p1 <- head(ireg,1)
                  p2 <- tail(ireg,1)

                  d <- .euDist(p1, p2)

                  unname(ifelse(d == 0, FALSE, TRUE))

            })


            # save closed polygons on the side
            closedPolygons <- regionPolygons[which(!isOpen)]


            if(validate){
                  cols <- rainbow(length(closedPolygons))
                  tmp <- do.call("rbind", closedPolygons)

                  xlim <- c(min(tmp$X), max(tmp$X))
                  ylim <- c(min(tmp$Y), max(tmp$Y))

                  for(iplot in 1:length(closedPolygons)){
                        if(iplot == 1){
                              plot(closedPolygons[[iplot]], type = "l", col = cols[iplot], asp = 1,
                                   xlim = xlim, ylim = ylim)
                        } else {
                              lines(closedPolygons[[iplot]], type = "l", col = cols[iplot])
                        }
                  }
            }

            # focus on open polygons
            openPolygons <- reg_polygons[which(isOpen)]

            if(validate){
                  cols <- rainbow(length(openPolygons))
                  tmp <- do.call("rbind", openPolygons)

                  xlim <- c(min(tmp$X), max(tmp$X))
                  ylim <- c(min(tmp$Y), max(tmp$Y))

                  for(iplot in 1:length(openPolygons)){
                        if(iplot == 1){
                              plot(openPolygons[[iplot]], type = "l", col = cols[iplot], asp = 1,
                                   xlim = xlim, ylim = ylim)
                        } else {
                              lines(openPolygons[[iplot]], type = "l", col = cols[iplot])
                        }
                  }
            }


            # list to store polygons to be connected -  start with the first segment
            correctedPolygons <- openPolygons[1]
            openPolygons <- openPolygons[-1]



            correctedPolygonsCounter <- 1
            openPolygonsCounter <- 1

            if(validate){
                  plot(correctedPolygons[[correctedPolygonsCounter]], type = "l", col = "black", asp = 1,
                       xlim = xlim, ylim = ylim)

                  colVec <- colorRampPalette(colors = c("grey", "red"))
                  colVec <- colVec(length(openPolygons))
            }


            while(length(openPolygons) > 0){

                  # tail of the current reg as reference
                  refPoint <- tail(correctedPolygons[[correctedPolygonsCounter]], n = 1)

                  # compute distances
                  tailPoints <- lapply(openPolygons, tail, n = 1)
                  headPoints <- lapply(openPolygons, head, n = 1)

                  #store in a df
                  df <- data.frame(distToHead = unlist(sapply(headPoints, euDist, p2 = refPoint)),
                                   distToTail = unlist(sapply(tailPoints, euDist, p2 = refPoint)))


                  # which row contains the min distance?
                  minIdx <- which(df == min(df), arr.ind = T)

                  # should it be reversed?
                  if(minIdx[2] == 2){
                        ord <- seq(nrow(openPolygons[[minIdx[1]]]), 1, -1)
                        openPolygons[[minIdx[1]]] <- openPolygons[[minIdx[1]]][ord, ]
                  }


                  plot(correctedPolygons[[correctedPolygonsCounter]], type = "l", col = "black", asp = 1,
                       xlim = xlim, ylim = ylim)
                  lines(openPolygons[[minIdx[1]]], type = "l", col = colVec[openPolygonsCounter])
                  #lines(openPolygons[[minIdx[1]]], type = "l", col = "red")


                  # append
                  correctedPolygons[[correctedPolygonsCounter]] <-
                        rbind(correctedPolygons[[correctedPolygonsCounter]], openPolygons[[minIdx[1]]])


                  # remove the current polygon from the openPolygons list
                  openPolygons <- openPolygons[-minIdx[1]]


                  # check if the corrected polygon has been closed?
                  d <- euDist(head(correctedPolygons[[correctedPolygonsCounter]],1),
                              tail(correctedPolygons[[correctedPolygonsCounter]],1))

                  # if the distance between the head and tail of the newly connected fragments is
                  # lower than a certain threshold, then assume it has been closed and start a new
                  # search for another connected_polygon

                  thresh <- 100
                  if(d < thresh){

                        # append the corrected polygon with the overall front point to close it completely
                        correctedPolygons[[correctedPolygonsCounter]] <-
                              rbind(correctedPolygons[[correctedPolygonsCounter]],
                                    head(correctedPolygons[[correctedPolygonsCounter]],1))

                        # check if there any other open segments left? then stard a new connected polygon
                        if(length(openPolygons) > 0){

                              correctedPolygonsCounter <- correctedPolygonsCounter + 1

                              # also drag initialize the new corrected_polygon with the next open_polygon
                              correctedPolygons[[correctedPolygonsCounter]] <- openPolygons[[1]]
                              openPolygons <- openPolygons[-c(1)]
                        }
                  }


                  # update open_polgon_counter
                  openPolygonsCounter <- openPolygonsCounter + 1

            }


            # ---------------------------------------
            # incomplete - needs to be tested
            # ---------------------------------------



            # add transformed annotations as new xml nodes (ROI)

            for(iregion in 1:length(regionPolygons)){

                  xmlCode <- paste0('<ROI Enabled="1" Name="', names(regionPolygons)[iregion],
                                    '" ShowSpectra="1" SpectrumColor="#000000"	Type="3">',

                                    paste0(apply(regionPolygons[[iregion]], 1, function(irow){
                                          paste0('<Point>',
                                                 irow[1],
                                                 ',',
                                                 irow[2],
                                                 '</Point>', ' \n')
                                    }), collapse = " "),

                                    '</ROI>')

                  # add ROI node
                  xml2::xml_add_child(misData, xml2::read_xml(xmlCode))


            }

      }


      xml2::write_xml(misData, outputPath)


      if(validate){

            regions <- getRegions(misPath = outputPath,
                                  plotRegions = TRUE,
                                  includeManualRegions = TRUE)

            rm(regions)

      }


      cat("Done.")

}


.euDist <- function(p1, p2){
      return(sqrt((p2[1] - p1[1])^2 + (p2[2] - p1[2])^2))
}

