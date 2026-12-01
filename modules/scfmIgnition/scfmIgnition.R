defineModule(sim, list(
  name = "scfmIgnition",
  description = "start a random number of fires",
  keywords = c("fire scfm ignition"),
  authors = c(
    person(c("Steve", "G"), "Cumming", email = "stevec@sbf.ulaval.ca", role = c("aut", "cre"))
  ),
  childModules = character(),
  version = list(scfmIgnition = "2.1.0.9000"),
  timeframe = as.POSIXlt(c(NA, NA)),
  timeunit = "year",
  citation = list("citation.bib"),
  documentation = list("README.md", "scfmIgnition.Rmd"), ## same file
  reqdPkgs = list(
    "sf", "SpaDES.tools", "terra",
    "PredictiveEcology/LandR (>= 1.1.1)",
    "PredictiveEcology/scfmutils@development (>= 2.0.9.9008)"
  ),
  loadOrder = list(after = c("scfmLandcoverInit", "scfmRegime", "scfmDriver"),
                   before = c("scfmEscape", "scfmSpread")),
  parameters = rbind(
    defineParameter(".studyAreaExpectsBuffer", "numeric", 0, 0, NA,
                      "This module's processes do not reach beyond the area results are wanted for. Read by ",
                      "SpaDES.core::simInit() to buffer studyAreaReporting into studyArea; set by the module, ",
                      "users cannot change it."),
    ## TODO: need a Flash parameter controlling fixed number of fires, a la Ratz (1995)
    defineParameter("dataYear", "numeric", 2011, 1985, 2020,
                    paste("used to select the year of landcover data used to create",
                          "`flammableMap` if the object is unsupplied")),
    defineParameter("pIgnition", "numeric", 0.001, 0, 1,
                    "default per-cell and time ignition probability if unsupplied."),
    defineParameter("startTime", "numeric", start(sim), NA, NA,
                    "simulation time of first ignition"),
    defineParameter("returnInterval", "numeric", 1.0, NA, NA,
                    "interval between main events"),
    defineParameter(".useCache", "logical", FALSE, NA, NA,
                    "Internal. Can be names of events or the whole module name; these will be cached by SpaDES")
  ),
  inputObjects = bindrows(
    expectsInput("fireRegimePolys", "sf", desc = "`fireRegimePolys` with ignition rate attribute"),
    expectsInput("fireRegimeRas", "SpatRaster", desc = "rasterized version of `fireRegimePolys`"),
    expectsInput("flammableMap", "SpatRaster", desc = "map of flammability"),
    expectsInput("rasterToMatch", "SpatRaster", desc = "template raster"),
    expectsInput("studyArea", "sf", desc = "studyArea polygon encapsulating `fireRegimePolys`")
    ),
  outputObjects = bindrows(
    createsOutput("ignitionLoci", "numeric", desc = "vector of ignition locations"),
    createsOutput("pIg", "SpatRaster", desc = "ignition probability raster")
  )
))

## event types
#   - type `init` is required for initialiazation

doEvent.scfmIgnition = function(sim, eventTime, eventType, debug = FALSE) {
  switch(
    eventType,
    init = {
      sim <- Init(sim)
      sim <- scheduleEvent(sim, P(sim)$startTime, "scfmIgnition", "ignite", eventPriority = 7.5)
    },
    ignite = {
      sim <- Ignite(sim)
      sim <- scheduleEvent(sim, time(sim) + P(sim)$returnInterval, "scfmIgnition", "ignite", eventPriority = 7.5)
    },
    warning(paste("Undefined event type: '", events(sim)[1, "eventType", with = FALSE],
                  "' in module '", events(sim)[1, "moduleName", with = FALSE], "'", sep = ""))
  )
  return(invisible(sim))
}

Init <- function(sim) {
  ## if either of these is a map, it needs to have NAs in the right place
  ##   and be conformant with flammableMap
  if (!is.null(sim$fireRegimePolys$pIgnition)) {
    sim$pIg <- scfmutils::fireRegimeParRaster(fireRegimePolys = sim$fireRegimePolys,
                                              column = "pIgnition",
                                              fireRegimeRas = sim$fireRegimeRas,
                                              flammableMap = sim$flammableMap)
  } else {
    warning("using default pIgnition as no 'ignitionRate' column found in fireRegimePolys")
    sim$pIg <- P(sim)$pIgnition #and pIg is a constant from the parameter list
  }

  sim$ignitionLoci <- NULL

  return(invisible(sim))
}

### template for your event1
Ignite <- function(sim) {

  ## TODO: this calcIgnitions could be simpler
  sim$ignitionLoci <- NULL #initialise FFS

  ignitions <- scfmutils::calcIgnitions(pIg = sim$pIg, fireRegimeRas = sim$fireRegimeRas)
  ## resample generates a random permutation of the elements of ignitions
  ## so that we don't always sequence in map index order. EJM pointed this out.
  sim$ignitionLoci <- SpaDES.tools:::resample(unlist(ignitions))

  return(invisible(sim))
}

.inputObjects <- function(sim) {
  cacheTags <- c(currentModule(sim), "function:.inputObjects")
  mod$dPath <- asPath(inputPath(sim), 1)
  message(currentModule(sim), ": using dataPath '", mod$dPath, "'.")

  if (!suppliedElsewhere("studyArea", sim)) {
    sim$studyArea <- LandR::randomStudyArea(size = 10000 * 6.25 * 1000)
  }

  if (!suppliedElsewhere("rasterToMatch", sim)) {
    sim$rasterToMatch <- rast(sim$studyArea, vals = 1, res = c(250, 250)) |>
      mask(sim$studyArea)
  }

  if (!suppliedElsewhere("fireRegimePolys", sim)) {
    sim$fireRegimePolys <- sim$studyArea
    sim$fireRegimePolys$PolyID <- 1
  }

  if (!suppliedElsewhere("fireRegimeRas", sim)) {
    sim$fireRegimeRas <- terra::rasterize(sim$fireRegimePolys,
                                          field = "PolyID",
                                          sim$rasterToMatch)
  }

  if (!suppliedElsewhere("flammableMap", sim)) {
    sim$flammableMap <- rast(sim$fireRegimeRas, vals = 1) |>
      postProcess(maskTo = sim$fireRegimePolys)
  }

  return(invisible(sim))
}
