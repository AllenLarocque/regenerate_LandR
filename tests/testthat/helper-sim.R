# A 4 x 4 landscape (the same as disturbanceApply_LandR's test helper, with the
# Biomass_core output columns mortality and aNPPAct and an ecoregionMap):
# pixelGroup 1 on pixels 1-8 (Pinu_con age 60 B 6000, Pice_gla age 30 B 2000),
# ecoregionGroup 1_01; pixelGroup 2 on pixels 9-16 (Pinu_con age 100 B 9000),
# ecoregionGroup 1_02. `youngInGroup2 = TRUE` adds a Pinu_con age 2 B 5 cohort
# to pixelGroup 2. B, age, mortality and aNPPAct are integer, as in LandR.
landscape <- function(youngInGroup2 = FALSE) {
  geom <- list(nrows = 4, ncols = 4, xmin = 0, xmax = 400, ymin = 0, ymax = 400)
  pixelGroupMap <- do.call(terra::rast, c(geom, list(vals = rep(1:2, each = 8L),
                                                      names = "pixelGroup")))
  ecoregionMap <- do.call(terra::rast, c(geom, list(vals = rep(1:2, each = 8L),
                                                     names = "ecoregionMap")))
  levels(ecoregionMap) <- data.frame(ID = 1:2, ecoregionGroup = c("1_01", "1_02"))
  ergs <- factor(c("1_01", "1_02"))
  cohortData <- data.table::data.table(
    pixelGroup = c(1L, 1L, 2L),
    ecoregionGroup = ergs[c(1L, 1L, 2L)],
    speciesCode = c("Pinu_con", "Pice_gla", "Pinu_con"),
    age = c(60L, 30L, 100L),
    B = c(6000L, 2000L, 9000L),
    mortality = c(50L, 20L, 90L),
    aNPPAct = c(100L, 40L, 80L)
  )
  if (youngInGroup2) {
    cohortData <- data.table::rbindlist(list(cohortData, data.table::data.table(
      pixelGroup = 2L, ecoregionGroup = ergs[2L], speciesCode = "Pinu_con",
      age = 2L, B = 5L, mortality = 0L, aNPPAct = 0L)))
  }
  list(pixelGroupMap = pixelGroupMap, cohortData = cohortData,
       ecoregionMap = ecoregionMap)
}

# Planned disturbance rows; any column can be overridden through `...`.
plannedRows <- function(...) {
  dt <- data.table::data.table(year = 1L, pixelIndex = 1L, speciesCode = NA_character_,
    ageMin = NA_integer_, ageMax = NA_integer_, severity = 1, severityBasis = "biomass",
    type = "clearcut", source = "test", stage = "planned", prescription = NA_character_)
  args <- list(...)
  if (length(args)) {
    n <- max(lengths(args), nrow(dt))
    dt <- dt[rep(1L, n)]
    dt[, names(args) := args]
  }
  dt
}

# Prescriptions used by the tests: natural, pl70sx30 (no delay) and plDelay2
# (Pinu_con only, regenDelay 2).
testPrescriptions <- function() {
  data.table::data.table(
    prescription = c("natural", "pl70sx30", "plDelay2"),
    speciesMix = list(numeric(0), c(Pinu_con = 0.7, Pice_gla = 0.3), c(Pinu_con = 1)),
    regenDelay = c(0L, 0L, 2L))
}

# The folder holding this module repo (the module folder name is the module name).
moduleRoot <- function() {
  root <- normalizePath(testthat::test_path("..", ".."), mustWork = TRUE)
  stopifnot(file.exists(file.path(root, "regenerate_LandR.R")))
  root
}

# A throwaway apply module standing in for disturbanceApply_LandR: each year at
# priority `applyPriority` it applies the rows of `testEvents` for the current
# year with disturbanceTable::applyDisturbanceEvents() and sets
# `appliedDisturbances` to the applied rows.
writeApplierModule <- function(dir) {
  mdir <- file.path(dir, "testApplier")
  dir.create(mdir, recursive = TRUE, showWarnings = FALSE)
  writeLines(c(
    'defineModule(sim, list(',
    '  name = "testApplier", description = "test applier", keywords = "test",',
    '  authors = person("A", "B", role = "aut"), childModules = character(0),',
    '  version = list(testApplier = "0.0.1"), timeframe = as.POSIXlt(c(NA, NA)),',
    '  timeunit = "year", citation = list(), documentation = list(),',
    '  reqdPkgs = list("data.table"),',
    '  parameters = bindrows(',
    '    defineParameter("applyPriority", "numeric", 3, NA, NA, "priority")),',
    '  inputObjects = bindrows(',
    '    expectsInput("testEvents", "data.table", desc = "planned rows"),',
    '    expectsInput("cohortData", "data.table", desc = "cohorts"),',
    '    expectsInput("pixelGroupMap", "SpatRaster", desc = "groups")),',
    '  outputObjects = bindrows(',
    '    createsOutput("appliedDisturbances", "data.table", desc = "applied rows"),',
    '    createsOutput("cohortData", "data.table", desc = "cohorts"),',
    '    createsOutput("pixelGroupMap", "SpatRaster", desc = "groups"))',
    '))',
    'doEvent.testApplier <- function(sim, eventTime, eventType) {',
    '  switch(eventType,',
    '    init = {',
    '      sim$appliedDisturbances <- disturbanceTable::newDisturbanceTable("applied")',
    '      sim <- scheduleEvent(sim, start(sim), "testApplier", "apply", P(sim)$applyPriority)',
    '    },',
    '    apply = {',
    '      ev <- sim$testEvents',
    '      if (is.null(ev)) ev <- disturbanceTable::newDisturbanceTable("planned")',
    '      ev <- ev[ev$year == as.integer(time(sim))]',
    '      out <- disturbanceTable::applyDisturbanceEvents(sim$cohortData,',
    '        sim$pixelGroupMap, ev, currentTime = as.integer(time(sim)))',
    '      sim$cohortData <- out$cohortData',
    '      sim$pixelGroupMap <- out$pixelGroupMap',
    '      sim$appliedDisturbances <- out$applied',
    '      sim <- scheduleEvent(sim, time(sim) + 1, "testApplier", "apply", P(sim)$applyPriority)',
    '    })',
    '  invisible(sim)',
    '}'
  ), file.path(mdir, "testApplier.R"))
  invisible(mdir)
}

# simInit() of the test applier and this module on the landscape.
# `regenPrescriptions = NULL` leaves the module's default.
makeSim <- function(testEvents = NULL, regenPrescriptions = testPrescriptions(),
                    params = list(), end = 1, youngInGroup2 = FALSE,
                    withApplier = TRUE) {
  mp <- tempfile("regenMods_")
  dir.create(mp)
  file.symlink(moduleRoot(), file.path(mp, "regenerate_LandR"))
  if (withApplier) writeApplierModule(mp)
  ls <- landscape(youngInGroup2)
  objs <- ls
  if (!is.null(testEvents)) objs$testEvents <- testEvents
  if (!is.null(regenPrescriptions)) objs$regenPrescriptions <- regenPrescriptions
  outDir <- tempfile("regen_")
  dir.create(outDir)
  mods <- if (withApplier) list("testApplier", "regenerate_LandR") else list("regenerate_LandR")
  SpaDES.core::simInit(
    times = list(start = 1, end = end),
    modules = mods,
    params = list(regenerate_LandR = params, .globals = list(verbose = FALSE)),
    paths = list(modulePath = mp, outputPath = outDir),
    objects = objs
  )
}

# Cohorts of the pixel group on pixel `pix`, sorted, without pixelGroup.
pixelCohorts <- function(sim, pix) {
  pg <- terra::values(sim$pixelGroupMap, mat = FALSE)[pix]
  cd <- sim$cohortData[pixelGroup == pg]
  cd <- cd[order(as.character(speciesCode), age)]
  cd[, pixelGroup := NULL][]
}

# A speciesEcoregion table (as Biomass_borealDataPrep makes it) with year 0 rows
# for every species x ecoregionGroup of the landscape; `drop` removes the rows
# whose "speciesCode x ecoregionGroup" is in it.
testSpeciesEcoregion <- function(drop = character(0), year = 0L) {
  se <- data.table::CJ(ecoregionGroup = c("1_01", "1_02"),
                       speciesCode = c("Pice_gla", "Pinu_con"))
  se[, `:=`(establishprob = 0.5, maxB = 10000L, maxANPP = 300, year = as.integer(year))]
  se[, ecoregionGroup := factor(ecoregionGroup)]
  se[!paste(speciesCode, ecoregionGroup, sep = " x ") %in% drop]
}

# One applied row (disturbanceTable::disturbanceTableColumns("applied")); any
# column can be overridden through `...`.
appliedRow <- function(...) {
  ar <- data.table::data.table(year = 1L, pixelIndex = 1L, speciesCode = "Pinu_con",
    ageMin = NA_integer_, ageMax = NA_integer_, severity = 1, severityBasis = "biomass",
    type = "clearcut", source = "test", stage = "applied", prescription = "pl70sx30",
    age = 60L, removedB = 6000)
  args <- list(...)
  if (length(args)) ar[, names(args) := args]
  ar
}

# Stub modules standing in for Biomass_borealDataPrep (creates cohortData and
# pixelGroupMap) and Biomass_core (expects and creates them), metadata only, to
# check the init order SpaDES derives from a module's loadOrder metadata.
writeStubLandRModules <- function(dir) {
  io <- c("cohortData", "pixelGroupMap")
  stub <- function(name, expects) {
    mdir <- file.path(dir, name)
    dir.create(mdir, recursive = TRUE, showWarnings = FALSE)
    ins <- if (expects)
      paste0("expectsInput('", io, "', 'ANY', desc = 'x')", collapse = ", ") else ""
    outs <- paste0("createsOutput('", io, "', 'ANY', desc = 'x')", collapse = ", ")
    writeLines(c(
      "defineModule(sim, list(",
      sprintf("  name = '%s', description = 'stub', keywords = 'test',", name),
      "  authors = person('A', 'B', role = 'aut'), childModules = character(0),",
      sprintf("  version = list(%s = '0.0.1'), timeframe = as.POSIXlt(c(NA, NA)),", name),
      "  timeunit = 'year', citation = list(), documentation = list(),",
      "  reqdPkgs = list('data.table'),",
      "  parameters = rbind(defineParameter('.useCache', 'logical', FALSE, NA, NA, 'x')),",
      sprintf("  inputObjects = bindrows(%s),", ins),
      sprintf("  outputObjects = bindrows(%s)", outs),
      "))",
      sprintf("doEvent.%s <- function(sim, eventTime, eventType) invisible(sim)", name)
    ), file.path(mdir, paste0(name, ".R")))
  }
  stub("Biomass_borealDataPrep", expects = FALSE)
  stub("Biomass_core", expects = TRUE)
  invisible(dir)
}

# The module order simInit() derives when this module is listed before the
# two stubs (no .inputObjects and no init are run).
derivedLoadOrder <- function() {
  mp <- tempfile("regenOrder_")
  dir.create(mp)
  file.symlink(moduleRoot(), file.path(mp, "regenerate_LandR"))
  writeStubLandRModules(mp)
  old <- options(spades.dotInputObjects = FALSE, spades.allowInitDuringSimInit = FALSE)
  on.exit(options(old), add = TRUE)
  sim <- SpaDES.core::simInit(
    times = list(start = 1, end = 1),
    modules = list("regenerate_LandR", "Biomass_core", "Biomass_borealDataPrep"),
    params = list(.globals = list(verbose = FALSE)),
    paths = list(modulePath = mp, outputPath = tempfile("regen_")),
    objects = landscape())
  unlist(SpaDES.core::modules(sim))
}
