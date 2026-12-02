# The post-fire event (postFireRegenPriority): LandR's serotiny and
# resprouting on this year's wildfire rows, after their cohorts were removed.

# LandR traits for the landscape's two species: Pinu_con serotinous (mature at
# 20), Pice_gla resprouting (ages 10-150; a test value). With
# `regen = TRUE` every draw succeeds (light, establishment and resprouting
# probabilities 1); with FALSE none does.
fireTraits <- function(regen = TRUE) {
  p <- if (regen) 1 else 0
  sp <- data.table::data.table(
    speciesCode = c("Pice_gla", "Pinu_con"), postfireregen = c("resprout", "serotiny"),
    resproutage_min = c(10L, 0L), resproutage_max = c(150L, 0L), resproutprob = c(p, 0),
    shadetolerance = c(1, 1), sexualmature = c(10L, 20L), longevity = c(250L, 250L))
  se <- testSpeciesEcoregion()
  se[, establishprob := p]
  list(species = sp, speciesEcoregion = se,
       sufficientLight = data.frame(speciesshadetolerance = 1:5, X0 = 1, X1 = 1, X2 = 1,
                                    X3 = 1, X4 = 1, X5 = 1))
}

# Wildfire rows on pixels 2 (Pinu_con 60, Pice_gla 30) and 10 (Pinu_con 100) in
# year 1, applied (cohorts removed) by the test applier at priority 3.
fireRows <- function() plannedRows(pixelIndex = c(2L, 10L), type = "wildfire",
                                   source = "testFire")

makeFireSim <- function(params = list(postFireRegenPriority = 5), regen = TRUE,
                        testEvents = fireRows(), ...) {
  sim <- makeSim(testEvents = testEvents, params = params, ...)
  tr <- fireTraits(regen)
  for (nm in names(tr)) sim[[nm]] <- tr[[nm]]
  sim$treedFirePixelTableSinceLastDisp <- data.table::data.table(
    pixelIndex = integer(0), pixelGroup = integer(0), burnTime = numeric(0))
  sim
}

# Each cell's cohorts (speciesCode, age, B), whatever the pixel-group numbering.
cellCohorts <- function(cohortData, pixelGroupMap, cells) {
  pg <- terra::values(pixelGroupMap, mat = FALSE)
  cd <- data.table::as.data.table(cohortData)[, c("pixelGroup", "speciesCode", "age", "B")]
  cd[, speciesCode := as.character(speciesCode)]
  out <- cd[data.table::data.table(pixelIndex = cells, pixelGroup = pg[cells]),
            on = "pixelGroup", nomatch = NULL, allow.cartesian = TRUE]
  out[, pixelGroup := NULL]
  data.table::setorderv(out, c("pixelIndex", "speciesCode", "age"))[]
}

test_that("by default there is no post-fire event", {
  sim <- SpaDES.core::spades(makeFireSim(params = list()), debug = FALSE)
  expect_false("postFireRegen" %in% SpaDES.core::completed(sim)$eventType)
  pg <- terra::values(sim$pixelGroupMap, mat = FALSE)
  expect_identical(pg[c(2L, 10L)], c(0L, 0L))  # burned and not regenerated
  expect_identical(nrow(sim$treedFirePixelTableSinceLastDisp), 0L)
})

test_that("burned pixels regenerate by serotiny and resprouting in the fire year", {
  set.seed(1)
  sim <- SpaDES.core::spades(makeFireSim(), debug = FALSE)
  done <- SpaDES.core::completed(sim)
  expect_equal(done[eventType == "postFireRegen"]$eventPriority, 5)
  cc <- cellCohorts(sim$cohortData, sim$pixelGroupMap, c(2L, 10L))
  expect_identical(cc$pixelIndex, c(2L, 2L, 10L))
  expect_identical(cc$speciesCode, c("Pice_gla", "Pinu_con", "Pinu_con"))
  expect_true(all(cc$age <= 1L & cc$B > 0))
  # other pixels are unchanged
  ls <- landscape()
  others <- setdiff(1:16, c(2L, 10L))
  expect_identical(cellCohorts(sim$cohortData, sim$pixelGroupMap, others),
                   cellCohorts(ls$cohortData, ls$pixelGroupMap, others))
  # LandR's table of burned pixels gains them, with burnTime 1
  tf <- sim$treedFirePixelTableSinceLastDisp
  expect_identical(tf$pixelIndex, c(2L, 10L))
  expect_equal(tf$burnTime, c(1, 1))
  expect_identical(tf$pixelGroup, terra::values(sim$pixelGroupMap, mat = FALSE)[c(2L, 10L)])
})

test_that("the regenerated cohorts are those of LandR::FireDisturbance()", {
  # FireDisturbance() on the state before the fire, with the same traits
  ls <- landscape()
  tr <- fireTraits()
  burn <- terra::rast(ls$pixelGroupMap, vals = NA)
  burn[c(2L, 10L)] <- 1
  set.seed(1)
  fd <- LandR::FireDisturbance(
    cohortData = data.table::copy(ls$cohortData), pixelGroupMap = ls$pixelGroupMap,
    rstCurrentBurn = burn, currentTime = 1, rasterToMatch = ls$pixelGroupMap,
    species = tr$species, sufficientLight = tr$sufficientLight,
    speciesEcoregion = tr$speciesEcoregion, inactivePixelIndex = integer(0),
    treedFirePixelTableSinceLastDisp = data.table::data.table(
      pixelIndex = integer(0), pixelGroup = integer(0), burnTime = numeric(0)),
    postFireRegenSummary = NULL, verbose = 0)
  set.seed(1)
  sim <- SpaDES.core::spades(makeFireSim(), debug = FALSE)
  expect_identical(cellCohorts(sim$cohortData, sim$pixelGroupMap, 1:16),
                   cellCohorts(fd$cohortData, fd$pixelGroupMap, 1:16))
})

test_that("pixels where nothing regenerates stay empty (old cohorts do not come back)", {
  sim <- SpaDES.core::spades(makeFireSim(regen = FALSE), debug = FALSE)
  pg <- terra::values(sim$pixelGroupMap, mat = FALSE)
  expect_identical(pg[c(2L, 10L)], c(0L, 0L))
  expect_identical(sim$treedFirePixelTableSinceLastDisp$pixelIndex, c(2L, 10L))
})

test_that("rows of other types (a clearcut) get no post-fire regeneration", {
  sim <- SpaDES.core::spades(makeFireSim(testEvents = plannedRows(pixelIndex = 2L)),
                             debug = FALSE)
  expect_identical(terra::values(sim$pixelGroupMap, mat = FALSE)[2L], 0L)
  expect_identical(nrow(sim$treedFirePixelTableSinceLastDisp), 0L)
})

test_that("burned pixels that still have cohorts stop the event", {
  # the fire rows are written but the cohorts not removed: severity 0.5
  sim <- makeFireSim(testEvents = plannedRows(pixelIndex = 2L, type = "wildfire",
                                              severity = 0.5))
  expect_error(SpaDES.core::spades(sim, debug = FALSE), "still have cohorts")
})

test_that("postFireRegenPriority must be above replantPriority", {
  expect_error(SpaDES.core::spades(makeFireSim(params = list(postFireRegenPriority = 3)),
                                   debug = FALSE), "must be above")
})

test_that("postFireRegeneration needs the LandR traits", {
  ls <- landscape()
  m <- makeFireSim()$.mods$regenerate_LandR
  expect_error(m$postFireRegeneration(fire = appliedRow(type = "wildfire"),
                                    cohortData = ls$cohortData,
                                    pixelGroupMap = ls$pixelGroupMap,
                                    ecoregionMap = ls$ecoregionMap, species = NULL,
                                    speciesEcoregion = testSpeciesEcoregion(),
                                    sufficientLight = data.frame(), currentTime = 1L),
               "needs species")
})
