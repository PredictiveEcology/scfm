defineModule(sim, list(
  name = "ageModule",
  description = paste("Deprecated: not part of the scfm parent module, and will be removed in a later release.",
                      "Creates and maintains a raster called `ageMap`."),
  keywords = c("forest age", "modelling course", "Lab 5"),
  authors = c(
    person(c("Steve", "G"), "Cumming", email = "stevec@sbf.ulaval.ca", role = c("aut", "cre"))
  ),
  childModules = character(),
  version = list(ageModule = "2.1.0.9000"),
  timeframe = as.POSIXlt(c(NA, NA)),
  timeunit = "year",
  citation = list("citation.bib"),
  documentation = list("README.txt", "ageModule.Rmd"),
  reqdPkgs = list("httr2", "RColorBrewer", "sf", "terra",
                  "PredictiveEcology/LandR@development",
                  ## prepInputsStandAgeMap(), which LandR re-exports, lives here: named so that a change
                  ## to it alone re-runs this module where a pipeline fingerprints modules by reqdPkgs
                  "PredictiveEcology/forestInputs@development (>= 0.0.1.9005)",
                  "PredictiveEcology/scfmutils@development (>= 2.0.1)"),
  parameters = rbind(
    defineParameter(".studyAreaExpectsBuffer", "numeric", 0, 0, NA,
                      "This module's processes do not reach beyond the area results are wanted for. Read by ",
                      "SpaDES.core::simInit() to buffer studyAreaReporting into studyArea; set by the module; ",
                      "a user may change it."),
    defineParameter("initialAge", "numeric", 99.0, 0, 1e4,
                    "initial age"),
    defineParameter("maxAge", "numeric", 200, 0, 2**16 - 1,
                    "maximum age for plotting"),
    defineParameter("returnInterval", "numeric", 1.0, NA, NA,
                    "Time interval between aging events"),
    defineParameter("startTime", "numeric", start(sim), NA, NA,
                    "Simulation time at which to initiate aging"),
    defineParameter(".plotInitialTime", "numeric", start(sim), NA, NA,
                    "This describes the simulation time at which the first plot event should occur"),
    defineParameter(".plotInterval", "numeric", 10, NA, NA,
                    "This describes the simulation time at which the first plot event should occur"),
    defineParameter(".plots", "character", c("screen", "png"), NA, NA,
                    "Used by `Plots()`, which can be optionally used here")
  ),
  inputObjects = bindrows(
    expectsInput("ageMap", "SpatRaster",
                 desc = "stand age map in study area, default is Canada national stand age map",
                 sourceURL = "http://tree.pfc.forestry.ca/kNN-StructureStandVolume.tar"),
    expectsInput("studyArea", "sf",
                 desc = "Polygon to use as the simulation study area.",
                 sourceURL = "http://sis.agr.gc.ca/cansis/nsdb/ecostrat/district/ecodistrict_shp.zip"),
    expectsInput("rasterToMatch", "SpatRaster",
                 desc = "template raster for raster GIS operations. Must be supplied by user."),
    expectsInput("rstCurrentBurn", "SpatRaster",
                 desc = "annual burn map created by `scfmSpread`.")
  ),
  outputObjects = bindrows(
    createsOutput("ageMap", "SpatRaster", desc = "map of vegetation age")
  )
))

doEvent.ageModule = function(sim, eventTime, eventType, debug = FALSE) {
  switch(eventType,
    init = {
      ### check for more detailed object dependencies:
      ### (use `checkObject` or similar)

      # do stuff for this event
      sim <- Init(sim)

      # schedule future event(s)
      sim <- scheduleEvent(sim, P(sim)$startTime, "ageModule", "age", eventPriority = 7.5)

      if (anyPlotting(P(sim)$.plots)) {
        sim <- scheduleEvent(sim, P(sim)$startTime, "ageModule", "plot", eventPriority = 7.5)
      }
    },
    age = {
      # do stuff for this event
      sim <- Age(sim)

      # schedule the next event
      sim <- scheduleEvent(sim, time(sim) + P(sim)$returnInterval, "ageModule", "age")
    },
    plot = {
      Plots(sim$ageMap, fn = scfmutils::plot_ageMap, type = P(sim)$.plots,
            filename = paste0("ageMap_year_", time(sim)),
            title = paste0("Age map: year ", time(sim)),
            maxAge = P(sim)$maxAge)

      sim <- scheduleEvent(sim, time(sim) + P(sim)$.plotInterval, "ageModule", "plot")
    },
    warning(paste("Undefined event type: '", events(sim)[1, "eventType", with = FALSE],
               "' in module '", events(sim)[1, "moduleName", with = FALSE], "'", sep = ""))
  )
  return(invisible(sim))
}

Init <- function(sim) {
  ## TODO: remove this workaround -- why isn't this 'being 'sticking' when done in .inputObjects??
  #my hunch is that ageMap is studyAreaCalibration sized if supplied in BBDP
  if (!compareGeom(sim$rasterToMatch, sim$ageMap, stopOnError = FALSE)) {
    ## ensure ageMap matches rasterToMatch
    sim$ageMap <- postProcess(sim$ageMap, rasterToMatch = sim$rasterToMatch)
  }

  return(invisible(sim))
}

Age <- function(sim) {

  newAges <- pmin(P(sim)$maxAge, as.vector(sim$ageMap) + P(sim)$returnInterval)
  sim$ageMap[] <- newAges

  if (!is.null(sim$rstCurrentBurn)) {
    compareGeom(sim$rasterToMatch, sim$ageMap, sim$rstCurrentBurn)
    burn <- sim$rstCurrentBurn[]
    sim$ageMap[!is.na(burn) & burn == 1] <- 0
  }

  return(invisible(sim))
}

.inputObjects <- function(sim) {
  dPath <- asPath(inputPath(sim), 1)

  if (!suppliedElsewhere("studyArea", sim)) {
    message("study area not supplied. Using random polygon in Alberta")

    studyArea <- pemisc::randomStudyArea(size = 2000000000, seed = 23657)
    sim$studyArea <- studyArea
  }

  if (!suppliedElsewhere("ageMap", sim)) {
    sim$ageMap <- LandR::prepInputsStandAgeMap(
      studyArea = sim$studyArea,
      rasterToMatch = sim$rasterToMatch,
      ageFun = "terra::rast",
      destinationPath = dPath,
      startTime  = start(sim)
    )
  }

  if (!suppliedElsewhere("rstCurrentBurn", sim)) {
    stop("Please supply rstCurrentBurn by running scfmSpread or another fire model")
  }

  return(invisible(sim))
}
