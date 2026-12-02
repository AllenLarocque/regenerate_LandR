defineModule(sim, list(
  name = "regenerate_LandR",
  description = paste(
    "Replants LandR cohorts after disturbance according to regenPrescriptions:",
    "each applied disturbance row names a prescription (a species mix with",
    "shares and a regeneration delay); after the delay, the disturbed pixels get",
    "planted cohorts of age 2. The prescription 'natural' plants nothing, so",
    "regeneration is left to the other modules (e.g. Biomass_core).",
    "Optionally (postFireRegenPriority), wildfire rows get LandR's post-fire",
    "regeneration (serotiny and resprouting, LandR::doSerotiny() and",
    "LandR::doResprouting()) in the fire year."
  ),
  keywords = c("regeneration", "planting", "harvest", "fire", "LandR", "cohorts",
               "disturbance table"),
  authors = c(
    person(c("Allen"), "Larocque", role = c("aut", "cre"),
           email = "38874024+AllenLarocque@users.noreply.github.com")
  ),
  childModules = character(0),
  version = list(regenerate_LandR = "0.1.0"),
  spatialExtent = terra::ext(rep(0, 4)),
  timeframe = as.POSIXlt(c(NA, NA)),
  timeunit = "year",
  citation = list("citation.bib"),
  documentation = list("README.md"),
  # init after the LandR modules that make cohortData and pixelGroupMap: this
  # module expects and creates both, and those dependency cycles would otherwise
  # let SpaDES place it anywhere. Modules named here but not in a run are ignored.
  loadOrder = list(after = c("Biomass_borealDataPrep", "Biomass_core")),
  reqdPkgs = list("SpaDES.core", "data.table", "terra",
                  "AllenLarocque/disturbanceTable@1c7e598250e005df4d21762e9a79dccfc18b04e6 (>= 0.2.0)",
                  "PredictiveEcology/LandR@development (>= 1.2.0.9064)"),
  parameters = bindrows(
    defineParameter("replantPriority", "numeric", 3.5, NA, NA,
                    paste("Event priority of the yearly replant event. It must run",
                          "after the apply event and before growth: apply priority <",
                          "replantPriority < 5 (Biomass_core Dispersal).")),
    defineParameter("initialB", "numeric", 10, 1, NA,
                    paste("Biomass (g/m2) of each planted cohort: every species with",
                          "share > 0 in the prescription's speciesMix is planted at",
                          "initialB (LandR's convention, as in LandR::plantNewCohorts()).",
                          "Keep it at or above Biomass_core's minCohortBiomass, or the",
                          "planted cohorts are removed before they grow.")),
    defineParameter("postFireRegenPriority", "numeric", NA, NA, NA,
                    paste("NA (default): no post-fire event. A number: each year at this",
                          "priority, the pixels of this year's applied rows whose type is",
                          "in postFireTypes regenerate as after a fire in LandR: serotiny",
                          "and resprouting of the species that grew there before",
                          "(LandR::doSerotiny(), LandR::doResprouting(), new cohorts added",
                          "by LandR::updateCohortData()), as LandR::FireDisturbance() does.",
                          "Set it after the event that writes the fire rows and removes",
                          "their cohorts (e.g. disturbanceApply_LandR's fireApplyPriority)",
                          "and before the next growth.")),
    defineParameter("postFireTypes", "character", "wildfire", NA, NA,
                    paste("Disturbance types treated as fire by the post-fire event. Used",
                          "only with postFireRegenPriority.")),
    defineParameter(".useCache", "logical", FALSE, NA, NA,
                    "Should caching of events or .inputObjects be used? Not used by events.")
  ),
  inputObjects = bindrows(
    expectsInput("appliedDisturbances", "data.table",
                 desc = paste("This year's applied disturbance rows",
                              "(disturbanceTable::disturbanceTableColumns('applied')),",
                              "from disturbanceApply_LandR. Every row must have stage",
                              "'applied' (the module stops otherwise). Only rows of the",
                              "current year are used; the prescription column (NA =",
                              "natural) names a row of regenPrescriptions."),
                 sourceURL = NA),
    expectsInput("regenPrescriptions", "data.table",
                 desc = paste("Regeneration prescriptions",
                              "(disturbanceTable::regenPrescriptionsColumns()): one row",
                              "per prescription with speciesMix (named shares summing to",
                              "1; numeric(0) plants nothing) and regenDelay (years).",
                              "Species with share > 0 are planted, each at initialB; the",
                              "share values are kept for growth models with stem density.",
                              "The 'natural' row must have an empty speciesMix. Defaults",
                              "to the single 'natural' row; validated every year."),
                 sourceURL = NA),
    expectsInput("cohortData", "data.table",
                 desc = paste("LandR cohort table with at least pixelGroup,",
                              "ecoregionGroup, speciesCode, age and B (g/m2)."),
                 sourceURL = NA),
    expectsInput("pixelGroupMap", "SpatRaster",
                 desc = "Map of pixel groups (cells key into cohortData$pixelGroup).",
                 sourceURL = NA),
    expectsInput("plantingQueue", "data.table",
                 desc = paste("Optional, to resume a run: plantings not yet done (see the",
                              "output). Rows already overdue are planted in the first",
                              "replant event. Defaults to an empty queue."),
                 sourceURL = NA),
    expectsInput("ecoregionMap", "SpatRaster",
                 desc = paste("LandR ecoregion map (from Biomass_borealDataPrep): a",
                              "categorical SpatRaster whose levels table has an",
                              "ecoregionGroup column. Gives the ecoregionGroup of",
                              "planted cohorts. Must have the same geometry as",
                              "pixelGroupMap (terra::compareGeom())."),
                 sourceURL = NA),
    expectsInput("speciesEcoregion", "data.table",
                 desc = paste("Optional: LandR species traits by ecoregionGroup and year",
                              "(from Biomass_borealDataPrep / Biomass_speciesParameters).",
                              "When present, every planted speciesCode x ecoregionGroup",
                              "must have a row in the latest year at or before the current",
                              "year (the rows Biomass_core uses), or the module stops",
                              "before planting. Required by the post-fire event."),
                 sourceURL = NA),
    expectsInput("species", "data.table",
                 desc = paste("Post-fire event only: LandR species traits (postfireregen,",
                              "sexualmature, resproutage_min, resproutage_max,",
                              "resproutprob, shadetolerance)."),
                 sourceURL = NA),
    expectsInput("sufficientLight", "data.frame",
                 desc = "Post-fire event only: LandR light requirements by shade tolerance.",
                 sourceURL = NA),
    expectsInput("inactivePixelIndex", "integer",
                 desc = "Post-fire event only, optional: pixels that never regenerate.",
                 sourceURL = NA),
    expectsInput("treedFirePixelTableSinceLastDisp", "data.table",
                 desc = paste("Post-fire event only, optional: LandR's table of pixels burned",
                              "since the last dispersal (pixelIndex, pixelGroup, burnTime),",
                              "read by Biomass_core's dispersal."),
                 sourceURL = NA)
  ),
  outputObjects = bindrows(
    createsOutput("cohortData", "data.table",
                  desc = "Cohort table with this year's planted cohorts."),
    createsOutput("pixelGroupMap", "SpatRaster",
                  desc = "Pixel group map after this year's planting."),
    createsOutput("regenPrescriptions", "data.table",
                  desc = paste("The regeneration prescriptions as validated (regenDelay",
                               "integer); NULL input becomes the natural default.")),
    createsOutput("plantingQueue", "data.table",
                  desc = paste("Plantings not yet due: one row per pixel with",
                               "pixelIndex (integer), prescription (character), dueYear",
                               "(integer: disturbed year + regenDelay) and disturbedYear",
                               "(integer).")),
    createsOutput("treedFirePixelTableSinceLastDisp", "data.table",
                  desc = paste("Post-fire event only: the year's burned pixels appended",
                               "(burnTime = the year), as LandR::FireDisturbance() does."))
  )
))

doEvent.regenerate_LandR <- function(sim, eventTime, eventType) {
  switch(
    eventType,
    init = {
      sim <- Init(sim)
      sim <- scheduleEvent(sim, start(sim), "regenerate_LandR", "replant",
                           eventPriority = P(sim)$replantPriority)
      if (!is.na(P(sim)$postFireRegenPriority))
        sim <- scheduleEvent(sim, start(sim), "regenerate_LandR", "postFireRegen",
                             eventPriority = P(sim)$postFireRegenPriority)
    },
    replant = {
      sim <- Replant(sim)
      sim <- scheduleEvent(sim, time(sim) + 1, "regenerate_LandR", "replant",
                           eventPriority = P(sim)$replantPriority)
    },
    postFireRegen = {
      sim <- PostFireRegen(sim)
      sim <- scheduleEvent(sim, time(sim) + 1, "regenerate_LandR", "postFireRegen",
                           eventPriority = P(sim)$postFireRegenPriority)
    },
    warning(noEventWarning(sim))
  )
  return(invisible(sim))
}

Init <- function(sim) {
  if (P(sim)$replantPriority >= 5)
    warning("regenerate_LandR: replantPriority (", P(sim)$replantPriority, ") is not ",
            "below 5, so planting runs after Biomass_core's Dispersal", call. = FALSE)
  initialB <- P(sim)$initialB
  if (!is.numeric(initialB) || length(initialB) != 1L || is.na(initialB) || initialB < 1)
    stop("regenerate_LandR: initialB must be a single number >= 1 (g/m2)", call. = FALSE)
  checkPostFireParams(P(sim)$postFireRegenPriority, P(sim)$replantPriority,
                      P(sim)$postFireTypes)
  sim$regenPrescriptions <- checkedRegenPrescriptions(sim$regenPrescriptions)
  sim$plantingQueue <- checkedPlantingQueue(sim$plantingQueue, sim$regenPrescriptions)
  return(invisible(sim))
}

Replant <- function(sim) {
  year <- as.integer(time(sim))
  applied <- sim$appliedDisturbances
  if (is.null(applied)) applied <- disturbanceTable::newDisturbanceTable("applied")
  checkAppliedStage(applied)
  applied <- applied[applied$year == year]

  # Everything is computed first; the simList is only changed at the end.
  # Validated every year: another module may set or change the table after Init.
  rp <- checkedRegenPrescriptions(sim$regenPrescriptions)
  q <- updatePlantingQueue(sim$plantingQueue, applied, rp, year)
  if (nrow(q$due)) {
    checkEcoregionMapGeometry(sim$ecoregionMap, sim$pixelGroupMap)
    out <- plantPrescriptions(
      cohortData = sim$cohortData, pixelGroupMap = sim$pixelGroupMap,
      queueDue = q$due, regenPrescriptions = rp,
      pixelEcoregion = pixelEcoregionGroups(sim$ecoregionMap, q$due$pixelIndex),
      initialB = P(sim)$initialB, currentTime = year,
      speciesEcoregion = sim$speciesEcoregion)
    sim$cohortData <- out$cohortData
    sim$pixelGroupMap <- out$pixelGroupMap
  }
  sim$regenPrescriptions <- rp
  sim$plantingQueue <- q$queue
  return(invisible(sim))
}

# The post-fire event: LandR's serotiny and resprouting on this year's fire rows.
PostFireRegen <- function(sim) {
  year <- as.integer(time(sim))
  applied <- sim$appliedDisturbances
  if (is.null(applied) || !nrow(applied)) return(invisible(sim))
  checkAppliedStage(applied)
  fire <- applied[applied$year == year & applied$type %in% P(sim)$postFireTypes]
  if (!nrow(fire)) return(invisible(sim))
  st <- P(sim, module = "Biomass_core")$successionTimestep
  out <- postFireRegeneration(
    fire = fire, cohortData = sim$cohortData, pixelGroupMap = sim$pixelGroupMap,
    ecoregionMap = sim$ecoregionMap, species = sim$species,
    speciesEcoregion = sim$speciesEcoregion, sufficientLight = sim$sufficientLight,
    inactivePixelIndex = sim$inactivePixelIndex, currentTime = year,
    successionTimestep = if (is.null(st)) 10L else st)
  sim$cohortData <- out$cohortData
  sim$pixelGroupMap <- out$pixelGroupMap
  sim$treedFirePixelTableSinceLastDisp <- appendTreedFirePixels(
    sim$treedFirePixelTableSinceLastDisp, out$burnedPixels, out$pixelGroupMap, year)
  return(invisible(sim))
}

.inputObjects <- function(sim) {
  if (!suppliedElsewhere("regenPrescriptions", sim)) {
    sim$regenPrescriptions <- defaultRegenPrescriptions()
  }
  return(invisible(sim))
}
