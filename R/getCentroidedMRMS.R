#' Extracts and loads FTICR centroided data
#'
#' This function extract and loads MRMS (FTICR) centroided data (peaklists) from the sqlite file "peaks.sqlite" which is generated upon
#' data acquisition when the "on-the-fly centroid detection" option is checked. The function additionally uses \code{msiImporter::getRegions}
#' function internally to extract regions information from the ".mis" file.
#'
#' @param sqlitePath    the path to the \code{peaks.sqlite} file.
#' @param misPath    optional, the path to the \code{.mis} file. If supplied, all spectra of the
#' centroided dataset will be labelled with its respective region, see `?labelSpectra`
#' and `?extractRegionLabels`.
#' @param ... additional arguments passed to `getRegions`.
#'
#' @return returns a list of `MassPeaks` objects (see `MALDIquant` documentation) containing the MSI centroided spectra.
#' Each \code{MassPeaks} object is labeled with the following attributes: Id, Chip, SpotName, RegionNumber, x,y-coordinates
#' ($imaging$pos), NumPeaks and the respective FWHM values. Additionally, if `misPath` is provided, an attribute `regionLabel`
#' is also added to the `metaData` slot of each spectrum. These attributes can be accessed via
#' \code{MALDIquant} method \code{metaData(MassPeakObject)$}.
#'
#' @export
#'
#' @author Denis Abu Sammour, \email{d.abu-sammour@hs-mannheim.de}
#'
#'

getCentroidedMRMS                 = function(sqlitePath, misPath = NULL, ...)
{

        if(!file.exists(sqlitePath)){
                stop("sqlite file does not exist. \n")
        }


       # _____________________________________________________________________________ sqlite            ----
       require(RSQLite, quietly = TRUE)

       #// Instantiate the dbDriver
       sqlite                      = DBI::dbDriver("SQLite")


       #// open connection
       cat("connecting to the sqlite file .. \n")
       con                         = RSQLite::dbConnect(sqlite, sqlitePath)


       #// request available tables
       conTables                   = RSQLite::dbListTables(con)
       #
       # [1] "AcquisitionKeys" "Properties"      "Spectra"


       #// request available fields in the "Spectra" table
       fields                      = RSQLite::dbListFields(conn = con, name = "Spectra")
       #
       #[1] "Id"                  "Chip"                "SpotName"            "RegionNumber"        "XIndexPos"           "YIndexPos"
       #[7] "AcquisitionKey"      "ParentMass"          "DateTime"            "CalibrationDateTime" "MotorPositionX"      "MotorPositionY"
       #[13] "NumSummations"       "LaserPower"          "LaserRepRate"        "NumPeaks"            "PeakMzValues"        "PeakIntensityValues"
       #[19] "PeakFwhmValues"      "PeakSnrValues"       "PeakFlags"           "BH"                  "BC"
       #


       #// Get the spectra IDs, chip, x and y coords, RegionNumber, NumPaeks :
       cat("fetching spectra attributes .. \n")

       df                          = RSQLite::dbGetQuery(conn = con,
                                                statement = "SELECT Id, Chip, SpotName, RegionNumber, XIndexPos, YIndexPos, NumPeaks,
                                                LaserPower, LaserRepRate, NumSummations FROM Spectra;")


       # get the mz axis for each spot
       cat("fetching peaks m/z axis for every spectrum .. \n")

       #mzQuery                     = dbSendQuery(conn = con, statement = "SELECT PeakMzValues FROM Spectra")
       #mzAxes                      = fetch(mzQuery, n = -1)
       mzAxes                      = RSQLite::dbGetQuery(conn = con, statement = "SELECT PeakMzValues FROM Spectra;")


       # read the binary data
       mzAxes                      = lapply(mzAxes$PeakMzValues, FUN = function(x) {
                                                        readBin(con = x, what = "double", n = length(x),
                                                                size = 8, signed = TRUE)
       })





       # get the intensities for each spot
       cat("fetching corresponding intensities for every spectrum .. \n")

       #intQuery                     = dbSendQuery(conn = con, statement = "SELECT peakIntensityValues FROM Spectra;")
       #intAxes                      = fetch(intQuery, n = -1)
       intAxes                     = RSQLite::dbGetQuery(conn = con, statement = "SELECT peakIntensityValues FROM Spectra;")

       # read the binary data
       intAxes                     = lapply(intAxes$PeakIntensityValues, FUN = function(x) {
                                                 readBin(con = x, what = "double", n = length(x),
                                                         size = 4, signed = TRUE)
       })


       # get the FWHM values for each spot
       cat("fetching corresponding FWHM for every spectrum .. \n")

       #intQuery                     = dbSendQuery(conn = con, statement = "SELECT peakIntensityValues FROM Spectra;")
       #intAxes                      = fetch(intQuery, n = -1)
       fwhm                        = RSQLite::dbGetQuery(conn = con, statement = "SELECT PeakFwhmValues FROM Spectra;")

       # read the binary data
       fwhm                        = lapply(fwhm$PeakFwhmValues, FUN = function(x) {

              if(!is.null(x))
              {
                     readBin(con = x, what = "double", n = length(x),
                             size = 4, signed = TRUE)
              } else
              {
                     NULL
              }

       })


       # get the FWHM values for each spot
       cat("fetching corresponding SNR for every spectrum .. \n")

       #intQuery                     = dbSendQuery(conn = con, statement = "SELECT peakIntensityValues FROM Spectra;")
       #intAxes                      = fetch(intQuery, n = -1)
       snr                         = RSQLite::dbGetQuery(conn = con, statement = "SELECT PeakSnrValues FROM Spectra;")

       # read the binary data
       snr                        = lapply(snr$PeakSnrValues, FUN = function(x) {

              if(!is.null(x))
              {
                     readBin(con = x, what = "double", n = length(x),
                             size = 4, signed = TRUE)
              } else
              {
                     NULL
              }

       })


       #// additionally get some other info from the properties table
       paramdf                     = RSQLite::dbGetQuery(conn = con,
                                                         statement = "SELECT * FROM Properties;")


       #// put the spectra into MassPeaks object of MALDIquant:
       cat("rebuilding a MassPeaks object .. \n")

       peaksList                   = list()

       for (ispot in 1 : length(mzAxes))
       {

              if(identical(snr[[ispot]], NULL))
              {
                     snr[[ispot]]  = rep.int(NA_real_, length(mzAxes[[ispot]]))
              }

              peaksList[[ispot]]   = MALDIquant::createMassPeaks(mass = mzAxes[[ispot]],
                                                     intensity = intAxes[[ispot]],
                                                     snr = snr[[ispot]],
                                                     metaData = list(numberInFile = df$Id[ispot],
                                                                     Chip = df$Chip[ispot],
                                                                     SpotName = df$SpotName[ispot],
                                                                     RegionNumber = df$RegionNumber[ispot],
                                                                     imaging = list(pos = c(x = df$XIndexPos[ispot],
                                                                                            y = df$YIndexPos[ispot])),
                                                                     NumPeaks = df$NumPeaks[ispot],
                                                                     LaserPower = df$LaserPower[ispot],
                                                                     LaserRepRate = df$LaserRepRate[ispot],
                                                                     NumSummations = df$NumSummations[ispot],
                                                                     SchemaType = paramdf$Value[paramdf$Key == "SchemaType"],
                                                                     AcquisitionDateTime = paramdf$Value[paramdf$Key == "AcquisitionDateTime"],
                                                                     rawMzLwr = paramdf$Value[paramdf$Key == "MzAcqRangeLower"],
                                                                     rawMzUpr = paramdf$Value[paramdf$Key == "MzAcqRangeUpper"],
                                                                     PeakWidthEstimateValue = paramdf$Value[paramdf$Key == "PeakWidthEstimateValue"],
                                                                     PeakWidthEstimateType = paramdf$Value[paramdf$Key == "PeakWidthEstimateType"],
                                                                     fwhm = fwhm[[ispot]]))
       }

       #// disconnect the DB
       RSQLite::dbDisconnect(con)




       cat("Done with data extraction. \n\n")

       if(!is.null(misPath)){

             # to fix have a common x,y-grid between the regions and the read sqlite file
             # first re-read the mis file but with the supplied xy-coordinates
             regions    <- getRegions(misPath = misPath,
                                      xyGridUser = as.data.frame(MALDIquant::coordinates(peaksList)),
                                      ...)

             peaksList <- labelSpectra(peaksList, regions)

       }

       return(peaksList)


}




