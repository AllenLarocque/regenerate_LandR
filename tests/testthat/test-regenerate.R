suppressPackageStartupMessages({
  library(SpaDES.core)
  library(data.table)
})

queueNames <- c("pixelIndex", "prescription", "dueYear", "disturbedYear")

test_that("natural prescription plants nothing", {
  ev <- rbindlist(list(
    plannedRows(pixelIndex = 1:2, prescription = NA_character_),
    plannedRows(pixelIndex = 3:4, prescription = "natural"),
    plannedRows(pixelIndex = 9L, severity = 0.5, type = "partialCut",
                prescription = "natural")))
  sim <- spades(makeSim(ev), debug = FALSE)

  ls <- landscape()
  expected <- disturbanceTable::applyDisturbanceEvents(
    ls$cohortData, ls$pixelGroupMap, ev, currentTime = 1L)
  expect_equal(sim$cohortData, expected$cohortData)
  expect_identical(terra::values(sim$pixelGroupMap, mat = FALSE),
                   terra::values(expected$pixelGroupMap, mat = FALSE))
  expect_equal(nrow(sim$plantingQueue), 0L)
  expect_equal(names(sim$plantingQueue), queueNames)
})

test_that("pl70sx30 plants two cohorts at age 2, each at initialB", {
  ls <- landscape()
  sim <- spades(makeSim(plannedRows(pixelIndex = 1:4, prescription = "pl70sx30")),
                debug = FALSE)
  pgv <- terra::values(sim$pixelGroupMap, mat = FALSE)
  expect_length(unique(pgv[1:4]), 1L)
  expect_false(pgv[1] %in% c(0, 1, 2))
  expect_equal(pgv[5:16], rep(1:2, c(4L, 8L)))
  cd <- pixelCohorts(sim, 1L)
  expect_equal(as.character(cd$speciesCode), c("Pice_gla", "Pinu_con"))
  expect_identical(cd$age, c(2L, 2L))
  expect_identical(cd$B, c(10L, 10L))
  expect_identical(cd$mortality, c(0L, 0L))
  expect_identical(cd$aNPPAct, c(0L, 0L))
  expect_equal(as.character(cd$ecoregionGroup), c("1_01", "1_01"))
  # no new columns, same classes; untouched groups unchanged
  expect_identical(names(sim$cohortData), names(ls$cohortData))
  expect_identical(lapply(sim$cohortData, class), lapply(ls$cohortData, class))
  expect_equal(sim$cohortData[pixelGroup %in% 1:2], ls$cohortData)
  expect_false("Provenance" %in% names(sim$cohortData))
  expect_true(all(sim$cohortData$pixelGroup %in% pgv))
  expect_equal(nrow(sim$plantingQueue), 0L)
})

test_that("regenDelay 2 plants in the due year", {
  sim <- makeSim(plannedRows(pixelIndex = 1:4, prescription = "plDelay2"), end = 2)
  sim <- spades(sim, debug = FALSE)
  pgv <- terra::values(sim$pixelGroupMap, mat = FALSE)
  expect_equal(pgv[1:4], rep(0, 4))
  expect_false(any(sim$cohortData$age == 2L))
  q <- sim$plantingQueue
  expect_equal(names(q), queueNames)
  expect_identical(q$pixelIndex, 1:4)
  expect_identical(q$dueYear, rep(3L, 4))
  expect_identical(q$disturbedYear, rep(1L, 4))
  expect_identical(q$prescription, rep("plDelay2", 4))

  end(sim) <- 3
  sim <- spades(sim, debug = FALSE)
  cd <- pixelCohorts(sim, 1L)
  expect_equal(as.character(cd$speciesCode), "Pinu_con")
  expect_identical(cd$age, 2L)
  expect_identical(cd$B, 10L)
  pgv <- terra::values(sim$pixelGroupMap, mat = FALSE)
  expect_length(unique(pgv[1:4]), 1L)
  expect_equal(nrow(sim$plantingQueue), 0L)
})

test_that("queued planting dropped if disturbed again", {
  ev <- rbindlist(list(
    plannedRows(pixelIndex = 1:2, severity = 0.5, type = "partialCut",
                prescription = "plDelay2"),
    plannedRows(year = 2L, pixelIndex = 1L, severity = 0.5, type = "partialCut",
                prescription = "natural")))
  sim <- makeSim(ev, end = 2)
  expect_message(sim <- spades(sim, debug = FALSE), "1 pixel")
  expect_identical(sim$plantingQueue$pixelIndex, 2L)
  expect_identical(sim$plantingQueue$dueYear, 3L)

  end(sim) <- 3
  sim <- spades(sim, debug = FALSE)
  pgv <- terra::values(sim$pixelGroupMap, mat = FALSE)
  expect_true(any(pixelCohorts(sim, 2L)$age == 2L))
  expect_false(any(pixelCohorts(sim, 1L)$age == 2L))
  expect_equal(nrow(sim$plantingQueue), 0L)
})

test_that("no duplicate cohort when planting into a group with a same-species age-2 cohort", {
  ev <- plannedRows(pixelIndex = 9L, severity = 0.5, ageMin = 50L, type = "partialCut",
                    prescription = "pl70sx30")
  sim <- spades(makeSim(ev, youngInGroup2 = TRUE), debug = FALSE)
  expect_equal(anyDuplicated(sim$cohortData[, .(pixelGroup, speciesCode, age)]), 0L)
  pgv <- terra::values(sim$pixelGroupMap, mat = FALSE)
  expect_false(pgv[9] %in% c(0, 1, 2))
  expect_equal(pgv[10:16], rep(2, 7))
  cd <- pixelCohorts(sim, 9L)
  expect_equal(as.character(cd$speciesCode), c("Pice_gla", "Pinu_con", "Pinu_con"))
  expect_identical(cd$age, c(2L, 2L, 100L))
  expect_identical(cd$B, c(10L, 15L, 4500L))
  expect_true(all(sim$cohortData$pixelGroup %in% pgv))
  expect_equal(as.character(cd$ecoregionGroup), rep("1_02", 3))
  # the rest of group 2 is unchanged
  expect_equal(nrow(sim$cohortData[pixelGroup == 2L]), 2L)
  expect_identical(sim$cohortData[pixelGroup == 2L & age == 2L, B], 5L)
})

test_that("missing prescription id stops", {
  sim <- makeSim(plannedRows(pixelIndex = 1L, prescription = "pl_missing"))
  expect_error(spades(sim, debug = FALSE), "pl_missing")
})

test_that("defaults", {
  sim <- makeSim(regenPrescriptions = NULL, withApplier = FALSE)
  expect_equal(P(sim, module = "regenerate_LandR")$replantPriority, 3.5)
  expect_equal(P(sim, module = "regenerate_LandR")$initialB, 10)
  expect_false(P(sim, module = "regenerate_LandR")$.useCache)
  rp <- sim$regenPrescriptions
  expect_equal(nrow(rp), 1L)
  expect_identical(rp$prescription, "natural")
  expect_identical(rp$speciesMix, list(numeric(0)))
  expect_identical(rp$regenDelay, 0L)
  ev <- completed(spades(sim, debug = FALSE))
  expect_equal(ev[moduleName == "regenerate_LandR" & eventType == "replant", eventPriority], 3.5)
})

test_that("replant runs at replantPriority", {
  sim <- makeSim(params = list(replantPriority = 4), withApplier = FALSE)
  ev <- completed(spades(sim, debug = FALSE))
  expect_equal(ev[moduleName == "regenerate_LandR" & eventType == "replant", eventPriority], 4)
})

test_that("plantPrescriptions groups pixels with the same old group and prescription together", {
  sim <- makeSim(withApplier = FALSE)
  fn <- sim$.mods$regenerate_LandR$plantPrescriptions
  ls <- landscape()
  q <- data.table(pixelIndex = c(5L, 6L, 9L), prescription = "pl70sx30",
                  dueYear = 1L, disturbedYear = 1L)
  pe <- data.table(pixelIndex = c(5L, 6L, 9L), ecoregionGroup = c("1_01", "1_01", "1_02"))
  out <- fn(ls$cohortData, ls$pixelGroupMap, q, testPrescriptions(), pe,
            initialB = 10, currentTime = 1L)
  pgv <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_equal(pgv[5], pgv[6])
  expect_false(pgv[5] %in% c(1, 2))
  expect_false(pgv[9] %in% c(1, 2, pgv[5]))
  expect_equal(pgv[c(1:4, 7:8)], rep(1, 6))
  expect_equal(pgv[10:16], rep(2, 7))
  expect_equal(nrow(out$cohortData[pixelGroup == pgv[5]]), 4L)
  expect_equal(nrow(out$cohortData[pixelGroup == pgv[9]]), 3L)
  # inputs not modified
  expect_equal(ls$cohortData, landscape()$cohortData)
})

test_that("factor speciesCode (as in Biomass_core) keeps its class and gains planted levels", {
  sim <- makeSim(withApplier = FALSE)
  fn <- sim$.mods$regenerate_LandR$plantPrescriptions
  ls <- landscape()
  cd <- copy(ls$cohortData)[, speciesCode := factor(speciesCode)]
  rp <- data.table(prescription = c("natural", "plSw"),
                   speciesMix = list(numeric(0), c(Pice_mar = 0.5, Pice_gla = 0.5)),
                   regenDelay = 0L)
  q <- data.table(pixelIndex = 5L, prescription = "plSw")
  pe <- data.table(pixelIndex = 5L, ecoregionGroup = "1_01")
  out <- fn(cd, ls$pixelGroupMap, q, rp, pe, initialB = 10, currentTime = 1L)
  expect_true(is.factor(out$cohortData$speciesCode))
  expect_true(is.factor(out$cohortData$ecoregionGroup))
  pg <- terra::values(out$pixelGroupMap, mat = FALSE)[5]
  new <- out$cohortData[pixelGroup == pg][order(as.character(speciesCode), age)]
  expect_equal(as.character(new$speciesCode), c("Pice_gla", "Pice_gla", "Pice_mar", "Pinu_con"))
  expect_identical(new$age, c(2L, 30L, 2L, 60L))
  expect_identical(new$B, c(10L, 2000L, 10L, 6000L))
  expect_equal(anyDuplicated(out$cohortData[, .(pixelGroup, speciesCode, age)]), 0L)
})

test_that("natural never plants: a non-empty natural mix stops, NA and natural are never planted", {
  bad <- testPrescriptions()
  bad$speciesMix[[1]] <- c(Pinu_con = 1)
  expect_error(spades(makeSim(plannedRows(pixelIndex = 1L), regenPrescriptions = bad),
                      debug = FALSE), "natural")

  # the planting path excludes the reserved id even for a table that skipped Init
  sim <- makeSim(withApplier = FALSE)
  m <- sim$.mods$regenerate_LandR
  rp <- disturbanceTable::validateRegenPrescriptions(bad)
  expect_false("natural" %in% m$plantingPrescriptions(rp))
  applied <- disturbanceTable::newDisturbanceTable("applied")
  applied <- rbindlist(list(applied, data.table(
    year = 1L, pixelIndex = c(1L, 2L), speciesCode = "Pinu_con", ageMin = NA_integer_,
    ageMax = NA_integer_, severity = 1, severityBasis = "biomass", type = "clearcut",
    source = "test", stage = "applied", prescription = c(NA, "natural"), age = 60L,
    removedB = 6000L)), use.names = TRUE)
  q <- m$updatePlantingQueue(NULL, applied, rp, 1L)
  expect_equal(nrow(q$queue) + nrow(q$due), 0L)
  ls <- landscape()
  out <- m$plantPrescriptions(ls$cohortData, ls$pixelGroupMap,
                              data.table(pixelIndex = 1L, prescription = "natural"), rp,
                              data.table(pixelIndex = 1L, ecoregionGroup = "1_01"),
                              initialB = 10, currentTime = 1L)
  expect_equal(out$cohortData, ls$cohortData)
})

test_that("the final merge never relabels untouched pixels or removes their cohorts", {
  sim <- makeSim(withApplier = FALSE)
  fn <- sim$.mods$regenerate_LandR$plantPrescriptions
  # map 1,1,2,3: groups 1 and 2 identical (Pinu_con age 2 B 10); group 3 is
  # Pinu_con age 2 B 20, which is what planting Pinu_con on pixel 1 makes
  pgm <- terra::rast(nrows = 2, ncols = 2, vals = c(1L, 1L, 2L, 3L))
  cd <- data.table(pixelGroup = 1:3, ecoregionGroup = factor("1_01"),
                   speciesCode = "Pinu_con", age = 2L, B = c(10L, 10L, 20L),
                   mortality = 0L, aNPPAct = 0L)
  rp <- data.table(prescription = c("natural", "pl"),
                   speciesMix = list(numeric(0), c(Pinu_con = 1)), regenDelay = 0L)
  out <- fn(cd, pgm, data.table(pixelIndex = 1L, prescription = "pl"), rp,
            data.table(pixelIndex = 1L, ecoregionGroup = "1_01"), initialB = 10,
            currentTime = 1L)
  expect_equal(terra::values(out$pixelGroupMap, mat = FALSE), c(3, 1, 2, 3))
  expect_equal(out$cohortData, cd)

  # map 1,1,2,0 with groups 1 and 2 identical and no existing match: a new group
  pgm <- terra::rast(nrows = 2, ncols = 2, vals = c(1L, 1L, 2L, 0L))
  out <- fn(cd[1:2], pgm, data.table(pixelIndex = 1L, prescription = "pl"), rp,
            data.table(pixelIndex = 1L, ecoregionGroup = "1_01"), initialB = 10,
            currentTime = 1L)
  expect_equal(terra::values(out$pixelGroupMap, mat = FALSE), c(3, 1, 2, 0))
  expect_equal(out$cohortData[pixelGroup %in% 1:2], cd[1:2])
  expect_identical(out$cohortData[pixelGroup == 3L, B], 20L)

  # two new groups (different prescriptions, same planted species) that end
  # up identical are merged with each other
  rp2 <- data.table(prescription = c("natural", "pl", "plB"),
                    speciesMix = list(numeric(0), c(Pinu_con = 1), c(Pinu_con = 1)),
                    regenDelay = 0L)
  pgm <- terra::rast(nrows = 2, ncols = 2, vals = c(0L, 0L, 0L, 0L))
  out <- fn(cd[0], pgm, data.table(pixelIndex = 1:2, prescription = c("pl", "plB")), rp2,
            data.table(pixelIndex = 1:2, ecoregionGroup = "1_01"), initialB = 10,
            currentTime = 1L)
  v <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_equal(v[1], v[2])
  expect_equal(nrow(out$cohortData), 1L)
})

test_that("a pixel with two prescriptions in one year: warning, last row wins", {
  ev <- rbindlist(list(
    plannedRows(pixelIndex = 9L, severity = 0.3, type = "partialCut", prescription = "plDelay2"),
    plannedRows(pixelIndex = 9L, severity = 0.3, type = "partialCut", prescription = "pl70sx30")))
  sim <- makeSim(ev)
  expect_warning(sim <- spades(sim, debug = FALSE), "1 pixel\\(s\\) have applied rows")
  expect_equal(nrow(sim$plantingQueue), 0L)
  cd <- pixelCohorts(sim, 9L)
  expect_setequal(as.character(cd[age == 2L, speciesCode]), c("Pinu_con", "Pice_gla"))
})

test_that("a winning natural row on a pixel with two prescriptions plants nothing", {
  ev <- rbindlist(list(
    plannedRows(pixelIndex = 9L, severity = 0.3, type = "partialCut", prescription = "plDelay2"),
    plannedRows(pixelIndex = 9L, severity = 0.3, type = "partialCut", prescription = "natural")))
  sim <- makeSim(ev, end = 3)
  expect_warning(sim <- spades(sim, debug = FALSE), "1 pixel\\(s\\) have applied rows")
  expect_equal(nrow(sim$plantingQueue), 0L)
  expect_false(any(sim$cohortData$age == 2L))
})

test_that("survivors and ecoregionMap disagreeing on ecoregionGroup stops", {
  sim <- makeSim(withApplier = FALSE)
  fn <- sim$.mods$regenerate_LandR$plantPrescriptions
  ls <- landscape()
  expect_error(
    fn(ls$cohortData, ls$pixelGroupMap, data.table(pixelIndex = 5L, prescription = "pl70sx30"),
       testPrescriptions(), data.table(pixelIndex = 5L, ecoregionGroup = "1_02"),
       initialB = 10, currentTime = 1L),
    "ecoregionGroup differs")
})

test_that("pixelEcoregionGroups reads the ecoregionGroup of the requested cells", {
  sim <- makeSim(withApplier = FALSE)
  fn <- sim$.mods$regenerate_LandR$pixelEcoregionGroups
  ls <- landscape()
  em <- ls$ecoregionMap
  em[16] <- NA
  out <- fn(em, c(1L, 9L, 16L))
  expect_identical(out$pixelIndex, c(1L, 9L, 16L))
  expect_identical(out$ecoregionGroup, c("1_01", "1_02", NA))
})

test_that("initialB below 1 is refused", {
  expect_error(spades(makeSim(params = list(initialB = 0), withApplier = FALSE),
                      debug = FALSE), "initialB")
})

test_that("regenPrescriptions is validated in the replant event; NULL is the natural default", {
  sim <- spades(makeSim(withApplier = FALSE), debug = FALSE)
  bad <- testPrescriptions()
  bad$speciesMix[[1]] <- c(Pinu_con = 1)
  sim$regenPrescriptions <- bad
  end(sim) <- 2
  expect_error(spades(sim, debug = FALSE), "natural")

  sim <- spades(makeSim(withApplier = FALSE), debug = FALSE)
  sim$regenPrescriptions <- NULL
  end(sim) <- 2
  sim <- spades(sim, debug = FALSE)
  expect_identical(sim$regenPrescriptions$prescription, "natural")
})

test_that("overdue queue rows on resume are planted in the first replant event", {
  sim <- makeSim(withApplier = FALSE)
  sim$plantingQueue <- data.table(pixelIndex = 1L, prescription = "pl70sx30",
                                  dueYear = 0L, disturbedYear = -1L)
  sim <- spades(sim, debug = FALSE)
  cd <- pixelCohorts(sim, 1L)
  expect_identical(cd[age == 2L, B], c(10L, 10L))
  expect_equal(nrow(sim$plantingQueue), 0L)
})

test_that("merge keys are exact: states that collide when pasted stay separate", {
  sim <- makeSim(withApplier = FALSE)
  fn <- sim$.mods$regenerate_LandR$plantPrescriptions
  keysFn <- sim$.mods$regenerate_LandR$pixelGroupKeys
  # group 3 (on the map) holds what planting pixel 1 makes, except for two
  # character columns that paste to the same string with a tab or a space
  pgm <- terra::rast(nrows = 2, ncols = 2, vals = c(1L, 1L, 3L, 0L))
  cd <- data.table(pixelGroup = c(1L, 3L), ecoregionGroup = factor("1_01"),
                   speciesCode = "Pinu_con", age = 2L, B = c(10L, 20L),
                   note1 = c("a", "a\tb"), note2 = c("b\tc", "c"))
  rp <- data.table(prescription = c("natural", "pl"),
                   speciesMix = list(numeric(0), c(Pinu_con = 1)), regenDelay = 0L)
  out <- fn(cd, pgm, data.table(pixelIndex = 1L, prescription = "pl"), rp,
            data.table(pixelIndex = 1L, ecoregionGroup = "1_01"), initialB = 10,
            currentTime = 1L)
  v <- terra::values(out$pixelGroupMap, mat = FALSE)
  expect_false(v[1] %in% c(1, 3))
  expect_identical(out$cohortData[pixelGroup == v[1], c(note1, note2, B)],
                   c("a", "b\tc", "20"))
  expect_equal(out$cohortData[pixelGroup == 3L], cd[2])

  # and with a space: ("a b", "c") vs ("a", "b c")
  k <- keysFn(data.table(pixelGroup = 1:2, x = c("a b", "a"), y = c("c", "b c")))
  expect_false(k$key[1] == k$key[2])
  # list columns are compared by value
  k <- keysFn(data.table(pixelGroup = 1:3, x = list(1L, "1", 1L)))
  expect_false(k$key[1] == k$key[2])
  expect_true(k$key[1] == k$key[3])
})

test_that("a supplied plantingQueue with factor or non-whole values is refused", {
  q <- data.table(pixelIndex = 1L, prescription = "pl70sx30", dueYear = 1L,
                  disturbedYear = 0L)
  bad <- list(
    copy(q)[, pixelIndex := factor(12L)],
    copy(q)[, pixelIndex := 1.5],
    copy(q)[, dueYear := 1.2],
    copy(q)[, disturbedYear := Inf],
    copy(q)[, dueYear := NA_integer_])
  for (b in bad) {
    sim <- makeSim(withApplier = FALSE)
    sim$plantingQueue <- b
    expect_error(spades(sim, debug = FALSE), "finite whole numbers")
  }
  sim <- makeSim(withApplier = FALSE)
  sim$plantingQueue <- copy(q)[, prescription := factor("pl70sx30")]
  expect_error(spades(sim, debug = FALSE), "must be character")
  # whole doubles are accepted
  sim <- makeSim(withApplier = FALSE)
  sim$plantingQueue <- copy(q)[, `:=`(pixelIndex = 1, dueYear = 1, disturbedYear = 0)]
  sim <- spades(sim, debug = FALSE)
  expect_identical(pixelCohorts(sim, 1L)[age == 2L, B], c(10L, 10L))
})

test_that("supplied plantingQueue: unknown prescription stops at init, empty mix dropped", {
  # due in year 5 but the run ends in year 1: only the init check can stop it
  sim <- makeSim(withApplier = FALSE, end = 1)
  sim$plantingQueue <- data.table(pixelIndex = 1L, prescription = "pl_missing",
                                  dueYear = 5L, disturbedYear = 0L)
  expect_error(spades(sim, debug = FALSE), "pl_missing")

  sim <- makeSim(withApplier = FALSE)
  sim$plantingQueue <- data.table(pixelIndex = 1:2, prescription = c("natural", "plDelay2"),
                                  dueYear = c(1L, 3L), disturbedYear = 0L)
  expect_message(sim <- spades(sim, debug = FALSE), "dropped 1 plantingQueue row")
  expect_identical(sim$plantingQueue$pixelIndex, 2L)
})

test_that("survivors with NA ecoregionGroup while the map has a value stops", {
  sim <- makeSim(withApplier = FALSE)
  fn <- sim$.mods$regenerate_LandR$plantPrescriptions
  ls <- landscape()
  cd <- copy(ls$cohortData)[pixelGroup == 1L, ecoregionGroup := NA]
  expect_error(
    fn(cd, ls$pixelGroupMap, data.table(pixelIndex = 5L, prescription = "pl70sx30"),
       testPrescriptions(), data.table(pixelIndex = 5L, ecoregionGroup = "1_01"),
       initialB = 10, currentTime = 1L),
    "ecoregionGroup differs")
})

test_that("NA ages do not disturb the merge; regenPrescriptions is declared as an output", {
  sim <- makeSim(withApplier = FALSE)
  fn <- sim$.mods$regenerate_LandR$mergeNewPixelGroups
  cd <- data.table(pixelGroup = c(1L, 2L, 3L), speciesCode = "Pinu_con",
                   age = c(NA, 2L, 2L), B = c(5L, 10L, 10L))
  out <- fn(cd, c(1, 2, 3, NA), newPGs = 3L)
  expect_equal(out$vals, c(1, 2, 2, NA))
  expect_equal(out$cohortData, cd[1:2])
  expect_true("regenPrescriptions" %in% SpaDES.core::outputObjects(sim, "regenerate_LandR")$objectName)
})

test_that("an ecoregionMap whose geometry differs from pixelGroupMap stops (pixel without survivors)", {
  ls <- landscape()
  # the same values on a grid shifted one cell east: cell 1 is not the same place
  shifted <- terra::rast(nrows = 4, ncols = 4, xmin = 100, xmax = 500, ymin = 0, ymax = 400,
                         vals = rep(1:2, each = 8L), names = "ecoregionMap")
  levels(shifted) <- data.frame(ID = 1:2, ecoregionGroup = c("1_01", "1_02"))
  # the clearcut removes every cohort on pixel 1, so no survivor check applies
  sim <- makeSim(plannedRows(pixelIndex = 1L, prescription = "pl70sx30"))
  sim$ecoregionMap <- shifted
  expect_error(spades(sim, debug = FALSE),
               "ecoregionMap must have the same geometry as pixelGroupMap")
  # nothing planted: the applier's clearcut is the only change
  expect_false(any(as.character(sim$cohortData$speciesCode) == "Pice_gla" &
                     sim$cohortData$age == 2L))
})

test_that("appliedDisturbances rows whose stage is not 'applied' stop the replant event", {
  sim <- makeSim(withApplier = FALSE)
  sim$appliedDisturbances <- rbindlist(list(
    appliedRow(), appliedRow(pixelIndex = 2L, stage = "planned"),
    appliedRow(pixelIndex = 3L, stage = NA_character_)))
  expect_error(spades(sim, debug = FALSE),
               paste0("appliedDisturbances has 2 row\\(s\\) whose stage is not \"applied\".*",
                      "first: year 1, pixelIndex 2, stage \"planned\""))
  expect_equal(nrow(sim$plantingQueue), 0L)
  expect_equal(sim$cohortData, landscape()$cohortData)

  # applied rows only: planted as before
  sim <- makeSim(withApplier = FALSE)
  sim$appliedDisturbances <- appliedRow(pixelIndex = 1L)
  sim <- spades(sim, debug = FALSE)
  expect_true(all(c("Pice_gla", "Pinu_con") %in%
                    as.character(pixelCohorts(sim, 1L)[age == 2L]$speciesCode)))
})

test_that("planted species without speciesEcoregion traits for the pixel's ecoregionGroup stop", {
  ev <- plannedRows(pixelIndex = 1:3, prescription = "pl70sx30")
  sim <- makeSim(ev)
  sim$speciesEcoregion <- testSpeciesEcoregion(drop = "Pice_gla x 1_01")
  expect_error(spades(sim, debug = FALSE),
               paste0("prescription pl70sx30 would plant 3 pixel\\(s\\) with species that have ",
                      "no speciesEcoregion traits in year 1.*Pice_gla x 1_01"))
  # only the latest year at or before the current year counts (as in Biomass_core)
  sim <- makeSim(ev)
  sim$speciesEcoregion <- rbindlist(list(testSpeciesEcoregion(drop = "Pice_gla x 1_01"),
                                         testSpeciesEcoregion(year = 2L)))
  expect_error(spades(sim, debug = FALSE), "Pice_gla x 1_01")
  sim <- makeSim(ev)
  sim$speciesEcoregion <- testSpeciesEcoregion(year = 2L)
  expect_error(spades(sim, debug = FALSE), "no speciesEcoregion traits in year 1")

  # complete traits: planted; no speciesEcoregion in the sim: no check
  sim <- makeSim(ev)
  sim$speciesEcoregion <- testSpeciesEcoregion()
  sim <- spades(sim, debug = FALSE)
  expect_equal(nrow(pixelCohorts(sim, 1L)[age == 2L]), 2L)
  sim <- spades(makeSim(ev), debug = FALSE)
  expect_equal(nrow(pixelCohorts(sim, 1L)[age == 2L]), 2L)
})

test_that("speciesEcoregion is declared as an input", {
  md <- SpaDES.core::moduleMetadata(module = "regenerate_LandR", path = dirname(moduleRoot()))
  expect_true("speciesEcoregion" %in% md$inputObjects$objectName)
})

test_that("loadOrder metadata: init after Biomass_borealDataPrep and Biomass_core", {
  ord <- derivedLoadOrder()
  lab <- paste(ord, collapse = " > ")
  expect_true(match("regenerate_LandR", ord) > match("Biomass_core", ord), label = lab)
  expect_true(match("regenerate_LandR", ord) > match("Biomass_borealDataPrep", ord), label = lab)
})

test_that("reqdPkgs pins disturbanceTable by commit with a version floor", {
  pk <- unlist(SpaDES.core::moduleMetadata(module = "regenerate_LandR",
                                           path = dirname(moduleRoot()))$reqdPkgs)
  expect_identical(grep("disturbanceTable", pk, value = TRUE),
                   paste0("AllenLarocque/disturbanceTable@",
                          "1c7e598250e005df4d21762e9a79dccfc18b04e6 (>= 0.2.0)"))
})
