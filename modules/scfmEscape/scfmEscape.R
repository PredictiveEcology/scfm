# Everything in this file gets sourced during simInit, and all functions and objects
#  are put into the simList. To use objects and functions, use sim$xxx.
defineModule(sim, list(
  name = "scfmEscape",
  description = paste("'Escapes' fire(s) from an initial set of loci returned by `scfmIgnition`,",
                      "and prepares the results for use by `scfmSpread`."),
  keywords = c("fire escape", "BEACONs"),
  authors = c(
    person(c("Steven", "G"), "Cumming", email = "stevec@sbf.ulaval.ca", role = c("aut")),
    person("Ian MS", "Eddy", email = "ian.eddy@nrcan-rncan.gc.ca", role = c("aut")),
    person("Alex M", "Chubaty", email = "achubaty@for-cast.ca", role = "ctb")
  ),
  childModules = character(),
  version = list(scfmEscape = "2.1.0.9001"),
  timeframe = as.POSIXlt(c(NA, NA)),
  timeunit = "year",
  citation = list("citation.bib"),
  documentation = list("README.md", "scfmEscape.Rmd"),
  reqdPkgs = list("data.table",
                  "PredictiveEcology/LandR (>= 1.1.1)",
                  "PredictiveEcology/reproducible@development",
                  "PredictiveEcology/scfmutils@development (>= 2.0.9.9008)",
                  "sf",
                  "PredictiveEcology/SpaDES.tools@development",
                  "terra"),
  parameters = rbind(
    defineParameter(".studyAreaExpectsBuffer", "numeric", 0, 0, NA,
                      "This module's processes do not reach beyond the area results are wanted for. Read by ",
                      "SpaDES.core::simInit() to buffer studyAreaReporting into studyArea; set by the module, ",
                      "users cannot change it."),
    defineParameter("dataYear", "numeric", 2011, 1985, 2020,
                    paste("used to select the year of landcover data used to create",
                          "`flammableMap` if the obejct is unsupplied.")),
    defineParameter("neighbours", "integer", 8L, 4L, 8L,
                    "Number of cell immediate neighbours (one of `4L` or `8L`)."),
    defineParameter("p0", "numeric", 0.1, 0, 1,
                    "probability of an ignition spreading to an unburned immediate neighbour"),
    defineParameter("returnInterval", "numeric", 1, NA, NA,
                    "This specifies the time interval between Escape events"),
    defineParameter("startTime", "numeric", start(sim, "year"), NA, NA,
                    "simulation time of first escape"),
    defineParameter(".useCache", "character", c(".inputObjects"), NA, NA,
                    "Internal. Can be names of events or the whole module name; these will be cached by SpaDES.")
  ),
  inputObjects = bindrows(
    expectsInput("fireRegimePolys", "sf", desc = "fire regime polys with ignition rate"),
    expectsInput("fireRegimeRas", "SpatRaster", desc = "rasterized version of `fireRegimePolys`"),
    expectsInput("flammableMap", "SpatRaster", desc = "map of flammability"),
    expectsInput("ignitionLoci", "numeric", desc = "pixel IDs where ignition occurs"),
    expectsInput("rasterToMatch", "SpatRaster", desc = "template raster"),
    expectsInput("studyArea", "sf", desc = "studyArea polygon encapsulating `fireRegimePolys`")
  ),
  outputObjects = bindrows(
    createsOutput("spreadState", "data.table",
                  desc = paste("stores the current fire spread state, with each fire's size cap (`maxBurnCells`);",
                               "`NULL` in a year with no ignitions")),
    createsOutput("p0", "SpatRaster", desc = "escape probability raster")
  )
))

## event types
#   - type `init` is required for initiliazation

doEvent.scfmEscape = function(sim, eventTime, eventType, debug = FALSE){
  switch(
    eventType,
    init = {
      sim <- Init(sim)
      sim <- scheduleEvent(sim, P(sim)$startTime, "scfmEscape", "escape", eventPriority = 7.5)
    },
    escape = {
      sim <- Escape(sim)

      sim <- scheduleEvent(sim, time(sim) + P(sim)$returnInterval, "scfmEscape", "escape", eventPriority = 7.5)
    },
    warning(paste("Undefined event type: '", events(sim)[1, "eventType", with = FALSE],
                  "' in module '", events(sim)[1, "moduleName", with = FALSE], "'", sep = ""))
  )
  return(invisible(sim))
}

### template initilization
Init <- function(sim) {
  sim$spreadState <- NULL

  if (!is.null(sim$fireRegimePolys$p0)) {
    sim$p0 <- scfmutils::fireRegimeParRaster(fireRegimePolys = sim$fireRegimePolys,
                                             column = "p0",
                                             fireRegimeRas = sim$fireRegimeRas,
                                             flammableMap = sim$flammableMap)
  } else {
    warning("using default escape prob as no `xxx` column found in fireRegimePolys")
    sim$p0 <- P(sim)$p0
  }

  return(invisible(sim))
}

Escape <- function(sim) {

  ## no ignitions, no fire: scfmSpread must not spread last year's escapes again
  sim$spreadState <- NULL
  if (length(sim$ignitionLoci) > 0) {
    ## Each fire's size cap (its fire regime polygon's maxBurnCells) is set where the fire starts, so
    ## spread2() counts the escape's pixels towards it when scfmSpread resumes the fire. spreadState
    ## carries it; a cap first given on resuming counts each fire as 1 pixel.
    maxSizes <- if (is.null(sim$fireRegimePolys$maxBurnCells)) NA_real_ else
      sim$fireRegimePolys$maxBurnCells[match(as.vector(sim$fireRegimeRas)[sim$ignitionLoci],
                                             sim$fireRegimePolys$PolyID)]
    ## scfmSpread resumes these fires. With options(spades.useSpreadCpp = TRUE), spread2() hands this
    ## call to spreadCpp(), which returns every pixel "inactive": nothing left to resume.
    opts <- options(spades.useSpreadCpp = FALSE)
    on.exit(options(opts), add = TRUE)
    sim$spreadState <- spread2(landscape = sim$flammableMap,
                               start = sim$ignitionLoci,
                               iterations = 1,
                               spreadProb = sim$p0,
                               directions = P(sim)$neighbours,
                               maxSize = maxSizes,
                               asRaster = FALSE)
  }

  return(invisible(sim))
}

## same model as scfmIgnition to enable standalone execution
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
    sim$flammableMap <- rast(sim$fireRegimeRas)
    sim$flammableMap[!is.na(sim$fireRegimeRas[])] <- 1

  }

  if (!suppliedElsewhere("ignitionLoci", sim)) {
    NAs <- which(is.na(as.vector(sim$flammableMap)))
    poss <- setdiff(1:ncell(sim$flammableMap), NAs)
    sim$ignitionLoci <- sample(poss, size = 5, replace = FALSE)
  }

  return(invisible(sim))
}
