# Helpers of regenerate_LandR: the prescriptions, the planting queue, the
# pixel -> ecoregionGroup lookup and the planting itself.

# The default regenPrescriptions: the single natural row (plants nothing).
defaultRegenPrescriptions <- function() {
  data.table::data.table(prescription = "natural", speciesMix = list(numeric(0)),
                         regenDelay = 0L)
}

# Validated regenPrescriptions: NULL is the default (natural only); the table
# must pass disturbanceTable::validateRegenPrescriptions(), and the reserved
# "natural" row must have an empty speciesMix (natural regeneration plants
# nothing).
checkedRegenPrescriptions <- function(rp) {
  if (is.null(rp)) rp <- defaultRegenPrescriptions()
  rp <- disturbanceTable::validateRegenPrescriptions(rp)
  if (length(rp$speciesMix[[match("natural", rp$prescription)]]))
    stop('regenerate_LandR: the "natural" prescription must have an empty speciesMix ',
         "(numeric(0)): natural regeneration plants nothing", call. = FALSE)
  rp
}

# An empty planting queue.
newPlantingQueue <- function() {
  data.table::data.table(pixelIndex = integer(0), prescription = character(0),
                         dueYear = integer(0), disturbedYear = integer(0))
}

# A supplied planting queue (e.g. on resume), checked against the queue
# schema and `regenPrescriptions`; NULL is an empty queue. pixelIndex, dueYear
# and disturbedYear must be finite whole numbers and prescription character
# (factors are refused, so no value is truncated or replaced by a factor
# code). Rows naming an unknown prescription stop; rows naming a prescription
# that plants nothing (e.g. "natural") are dropped with a message.
checkedPlantingQueue <- function(queue, regenPrescriptions) {
  if (is.null(queue)) return(newPlantingQueue())
  if (!is.data.frame(queue))
    stop("regenerate_LandR: plantingQueue must be a data.table", call. = FALSE)
  cols <- names(newPlantingQueue())
  miss <- setdiff(cols, names(queue))
  if (length(miss))
    stop("regenerate_LandR: plantingQueue is missing column(s): ",
         paste(miss, collapse = ", "), call. = FALSE)
  queue <- data.table::as.data.table(queue)[, cols, with = FALSE]
  for (nm in c("pixelIndex", "dueYear", "disturbedYear")) {
    x <- queue[[nm]]
    if (!is.numeric(x) || is.factor(x) || any(!is.finite(x)) || any(x != round(x)) ||
        any(abs(x) > .Machine$integer.max))
      stop("regenerate_LandR: plantingQueue$", nm, " must hold finite whole numbers ",
           "(integer or double, not factor)", call. = FALSE)
    data.table::set(queue, j = nm, value = as.integer(x))
  }
  if (!is.character(queue$prescription) || anyNA(queue$prescription))
    stop("regenerate_LandR: plantingQueue$prescription must be character with no NA",
         call. = FALSE)
  if (anyDuplicated(queue$pixelIndex) || any(queue$pixelIndex < 1L))
    stop("regenerate_LandR: plantingQueue must have one row per pixel (pixelIndex >= 1)",
         call. = FALSE)
  checkPrescriptionIds(queue$prescription, regenPrescriptions)
  noPlant <- !queue$prescription %in% plantingPrescriptions(regenPrescriptions)
  if (any(noPlant)) {
    message("regenerate_LandR: dropped ", sum(noPlant), " plantingQueue row(s) whose ",
            "prescription plants nothing")
    queue <- queue[!noPlant]
  }
  queue
}

# The ecoregionGroup of each pixel in `pixelIndex`, read from `ecoregionMap`
# the way Biomass_core reads it: the map is a categorical SpatRaster (made by
# LandR::makeEcoregionMap()) whose levels table has an ID column (its first
# column) and an `ecoregionGroup` column; Biomass_core looks pixel values up
# with factorValues2(ecoregionMap, values, att = "ecoregionGroup"). Only the
# requested cells are read.
# Returns a data.table pixelIndex, ecoregionGroup (character; NA where the map
# is NA).
pixelEcoregionGroups <- function(ecoregionMap, pixelIndex) {
  if (!inherits(ecoregionMap, "SpatRaster"))
    stop("regenerate_LandR: ecoregionMap must be a SpatRaster", call. = FALSE)
  lv <- terra::cats(ecoregionMap)[[1]]
  if (is.null(lv) || !NROW(lv) || !"ecoregionGroup" %in% names(lv))
    stop("regenerate_LandR: ecoregionMap must be a categorical SpatRaster whose levels ",
         "have an ecoregionGroup column (as made by LandR::makeEcoregionMap())",
         call. = FALSE)
  v <- if (length(pixelIndex)) terra::extract(ecoregionMap, pixelIndex, raw = TRUE)[, 1L]
       else numeric(0)
  data.table::data.table(
    pixelIndex = as.integer(pixelIndex),
    ecoregionGroup = as.character(lv$ecoregionGroup[match(v, lv[[1L]])]))
}

# Stops unless ecoregionMap is a SpatRaster with the same geometry (extent,
# rows and columns, resolution, CRS) as pixelGroupMap: planting reads both by
# cell index, so on another grid a cell's ecoregionGroup would come from
# another place. (The survivor check cannot catch that on a pixel where the
# disturbance removed every cohort.)
checkEcoregionMapGeometry <- function(ecoregionMap, pixelGroupMap) {
  if (!inherits(ecoregionMap, "SpatRaster"))
    stop("regenerate_LandR: ecoregionMap must be a SpatRaster", call. = FALSE)
  same <- terra::compareGeom(ecoregionMap, pixelGroupMap, lyrs = FALSE, crs = TRUE,
                             ext = TRUE, rowcol = TRUE, res = TRUE, stopOnError = FALSE,
                             messages = FALSE)
  if (!isTRUE(same))
    stop("regenerate_LandR: ecoregionMap must have the same geometry as pixelGroupMap ",
         "(extent, rows and columns, resolution and CRS; see terra::compareGeom()); ",
         "ecoregionMap: ", paste(as.vector(terra::ext(ecoregionMap)), collapse = " "),
         ", ", terra::nrow(ecoregionMap), " x ", terra::ncol(ecoregionMap),
         "; pixelGroupMap: ", paste(as.vector(terra::ext(pixelGroupMap)), collapse = " "),
         ", ", terra::nrow(pixelGroupMap), " x ", terra::ncol(pixelGroupMap), call. = FALSE)
  invisible(NULL)
}

# Stops unless every row of appliedDisturbances has stage "applied": replanting
# takes these rows as evidence that a disturbance happened, which planned rows
# (or rows with a missing stage) are not.
checkAppliedStage <- function(applied) {
  if (!nrow(applied)) return(invisible(NULL))
  if (is.null(applied$stage))
    stop("regenerate_LandR: appliedDisturbances has no stage column", call. = FALSE)
  bad <- which(is.na(applied$stage) | applied$stage != "applied")
  if (length(bad)) {
    q <- function(x) if (is.na(x)) "NA" else paste0('"', x, '"')
    i <- bad[1L]
    stop("regenerate_LandR: appliedDisturbances has ", length(bad), " row(s) whose stage ",
         'is not "applied"; only applied rows are replanted (first: year ',
         applied$year[i], ", pixelIndex ", applied$pixelIndex[i], ", stage ",
         q(applied$stage[i]), ", source ", q(applied$source[i]), ")", call. = FALSE)
  }
  invisible(NULL)
}

# Stops if a planted speciesCode x ecoregionGroup has no row in speciesEcoregion
# for `currentTime`: the rows of its latest year at or before currentTime, the
# rows Biomass_core uses (LandR::speciesEcoregionLatestYear()); Biomass_core
# would otherwise stop on the planted cohorts in its growth step. One line per
# prescription, with its number of pixels and the missing combinations.
# NULL speciesEcoregion (not in the run) is not checked.
# @param px data.table pixelIndex, prescription, ecoregionGroup (pixels to plant).
# @param mix data.table prescription, speciesCode (species planted per prescription).
checkPlantedTraits <- function(px, mix, speciesEcoregion, currentTime) {
  if (is.null(speciesEcoregion)) return(invisible(NULL))
  se <- data.table::as.data.table(speciesEcoregion)
  if (!all(c("speciesCode", "ecoregionGroup") %in% names(se)))
    stop("regenerate_LandR: speciesEcoregion must have speciesCode and ecoregionGroup columns",
         call. = FALSE)
  if ("year" %in% names(se)) {
    se <- se[se$year <= currentTime]
    if (nrow(se)) se <- se[se$year == max(se$year)]
  }
  have <- paste(as.character(se$speciesCode), as.character(se$ecoregionGroup), sep = " x ")
  need <- mix[, c("prescription", "speciesCode")][
    px[, c("pixelIndex", "prescription", "ecoregionGroup")], on = "prescription",
    allow.cartesian = TRUE, nomatch = NULL]
  need[, combo := paste(as.character(speciesCode), ecoregionGroup, sep = " x ")]
  miss <- need[!combo %in% have]
  if (nrow(miss)) {
    perPresc <- miss[, list(nPix = data.table::uniqueN(pixelIndex),
                            combos = paste(sort(unique(combo)), collapse = ", ")),
                     by = "prescription"]
    stop("regenerate_LandR: ", paste0("prescription ", perPresc$prescription,
                                      " would plant ", perPresc$nPix, " pixel(s) with species ",
                                      "that have no speciesEcoregion traits in year ",
                                      currentTime, " for the pixel's ecoregionGroup (",
                                      perPresc$combos, ")", collapse = "; "),
         ". Biomass_core needs those traits to grow the planted cohorts; check the ",
         "prescription's species against speciesEcoregion.", call. = FALSE)
  }
  invisible(NULL)
}

# Stops if `ids` holds prescription ids that are not rows of regenPrescriptions.
checkPrescriptionIds <- function(ids, regenPrescriptions) {
  ids <- unique(as.character(ids[!is.na(ids)]))
  miss <- setdiff(ids, regenPrescriptions$prescription)
  if (length(miss))
    stop("regenerate_LandR: prescription(s) not found in regenPrescriptions: ",
         paste(miss, collapse = ", "), call. = FALSE)
  invisible(NULL)
}

# Prescriptions that plant something: a non-empty speciesMix, and never the
# reserved "natural".
plantingPrescriptions <- function(regenPrescriptions) {
  p <- regenPrescriptions$prescription[lengths(regenPrescriptions$speciesMix) > 0L]
  setdiff(p, "natural")
}

# Updates the planting queue with this year's applied rows and splits off the
# rows due now.
# - Queued rows whose pixel was disturbed again this year are dropped (with a
#   message giving the number of pixels): the new disturbance's prescription
#   decides what regenerates there.
# - Each disturbed pixel takes the prescription of its last applied row of the
#   year (NA is natural); a warning gives the number of pixels whose rows name
#   more than one prescription.
# - Pixels whose prescription plants something are queued with
#   dueYear = year + regenDelay.
# Returns list(queue = rows not yet due, due = rows with dueYear <= year); rows
# overdue on a resumed run (dueYear < year) are planted now (catch-up).
updatePlantingQueue <- function(queue, applied, regenPrescriptions, year) {
  year <- as.integer(year)
  if (is.null(queue)) queue <- newPlantingQueue()
  checkPrescriptionIds(applied$prescription, regenPrescriptions)

  if (nrow(applied)) {
    disturbed <- unique(applied$pixelIndex)
    drop <- queue$pixelIndex %in% disturbed
    if (any(drop)) {
      message("regenerate_LandR: dropped queued planting for ",
              length(unique(queue$pixelIndex[drop])),
              " pixel(s) disturbed again before planting")
      queue <- queue[!drop]
    }
    presc <- data.table::data.table(
      pixelIndex = as.integer(applied$pixelIndex),
      prescription = data.table::fifelse(is.na(applied$prescription), "natural",
                                         as.character(applied$prescription)))
    perPix <- presc[, list(prescription = prescription[.N],
                           nPresc = data.table::uniqueN(prescription)),
                    by = "pixelIndex"]
    nConflict <- sum(perPix$nPresc > 1L)
    if (nConflict)
      warning("regenerate_LandR: ", nConflict, " pixel(s) have applied rows with more ",
              "than one prescription in year ", year, "; the last row's prescription ",
              "is used", call. = FALSE)
    perPix <- perPix[prescription %in% plantingPrescriptions(regenPrescriptions)]
    if (nrow(perPix)) {
      delay <- regenPrescriptions$regenDelay[match(perPix$prescription,
                                                   regenPrescriptions$prescription)]
      new <- data.table::data.table(pixelIndex = perPix$pixelIndex,
                                    prescription = perPix$prescription,
                                    dueYear = year + as.integer(delay),
                                    disturbedYear = year)
      queue <- data.table::rbindlist(list(queue, new), use.names = TRUE)
    }
  }
  isDue <- queue$dueYear <= year
  list(queue = queue[!isDue], due = queue[isDue])
}

# Plants the due rows of the planting queue.
#
# Each queued pixel gets one cohort of age 2 (the age LandR::plantNewCohorts()
# gives planted cohorts) for each species with share > 0 in its prescription's
# speciesMix, each with B = initialB (LandR's convention, as in
# plantNewCohorts(); rounded to integer when cohortData$B is integer),
# `mortality` and `aNPPAct` 0 where cohortData has them, and NA in any other
# column. The shares decide which species are planted; LandR has no stem
# density, so the share values are kept in the prescription for other growth
# models and do not split B. The planted cohorts join the pixel's surviving
# cohorts; a surviving cohort of the same species and age 2 gets the planted B
# added instead of a second row. Pixels with the same old pixel group,
# ecoregionGroup and prescription get one new pixel group (other pixels of
# their old group are not changed); old groups left without pixels are
# removed. A new group whose cohorts are identical (over all cohortData
# columns) to an existing group takes that group's ID, and identical new
# groups are merged with each other; existing groups and their other pixels
# are never changed.
#
# @param cohortData,pixelGroupMap LandR cohort table and pixel group map (not
#   modified).
# @param queueDue data.table with pixelIndex (one row per pixel) and
#   prescription (and dueYear, which must be <= currentTime, if present).
# @param regenPrescriptions validated regenPrescriptions.
# @param pixelEcoregion data.table pixelIndex, ecoregionGroup.
# @param initialB biomass (g/m2) of each planted cohort.
# @param currentTime the current year.
# @param speciesEcoregion optional LandR speciesEcoregion; when given, every
#   planted speciesCode x ecoregionGroup must have traits for currentTime
#   (checkPlantedTraits()).
# @return list(cohortData, pixelGroupMap).
plantPrescriptions <- function(cohortData, pixelGroupMap, queueDue, regenPrescriptions,
                               pixelEcoregion, initialB, currentTime,
                               speciesEcoregion = NULL) {
  cohortData <- data.table::as.data.table(cohortData)
  if (!is.numeric(initialB) || length(initialB) != 1L || is.na(initialB) || initialB <= 0)
    stop("regenerate_LandR: initialB must be a single positive number", call. = FALSE)
  miss <- setdiff(c("pixelIndex", "prescription"), names(queueDue))
  if (length(miss))
    stop("regenerate_LandR: queueDue is missing column(s): ", paste(miss, collapse = ", "),
         call. = FALSE)
  if (anyDuplicated(queueDue$pixelIndex))
    stop("regenerate_LandR: queueDue must have one row per pixel", call. = FALSE)
  if (!is.null(queueDue$dueYear) && any(queueDue$dueYear > currentTime))
    stop("regenerate_LandR: queueDue has rows not due by year ", currentTime, call. = FALSE)
  checkPrescriptionIds(queueDue$prescription, regenPrescriptions)

  # one row per prescription and planted species (share > 0), each B = initialB
  plantB <- if (is.integer(cohortData$B)) as.integer(round(initialB)) else as.numeric(initialB)
  if (plantB <= 0)
    stop("regenerate_LandR: initialB rounds to 0 for integer B", call. = FALSE)
  mix <- data.table::rbindlist(lapply(plantingPrescriptions(regenPrescriptions), function(p) {
    m <- regenPrescriptions$speciesMix[[match(p, regenPrescriptions$prescription)]]
    data.table::data.table(prescription = p, speciesCode = unique(names(m)[m > 0]))
  }))
  if (!nrow(mix)) mix <- data.table::data.table(prescription = character(0),
                                                speciesCode = character(0))
  mix[, B := rep(plantB, .N)]

  px <- data.table::data.table(pixelIndex = as.integer(queueDue$pixelIndex),
                               prescription = as.character(queueDue$prescription))
  px <- px[prescription %in% mix$prescription]
  if (!nrow(px)) return(list(cohortData = cohortData, pixelGroupMap = pixelGroupMap))

  pgv <- terra::values(pixelGroupMap, mat = FALSE)
  if (any(px$pixelIndex < 1L | px$pixelIndex > length(pgv)))
    stop("regenerate_LandR: pixelIndex outside pixelGroupMap", call. = FALSE)
  px[, oldPG := pgv[pixelIndex]]
  if (anyNA(px$oldPG))
    stop("regenerate_LandR: ", sum(is.na(px$oldPG)), " pixel(s) to plant are NA in ",
         "pixelGroupMap (outside the simulated area)", call. = FALSE)
  px[, ecoregionGroup := as.character(
    pixelEcoregion$ecoregionGroup[match(pixelIndex, pixelEcoregion$pixelIndex)])]
  if (anyNA(px$ecoregionGroup))
    stop("regenerate_LandR: ", sum(is.na(px$ecoregionGroup)), " pixel(s) to plant have ",
         "no ecoregionGroup", call. = FALSE)

  # survivors and the map must agree on the ecoregionGroup (one per group)
  survErg <- unique(cohortData[pixelGroup %in% px$oldPG,
                               list(oldPG = pixelGroup,
                                    survErg = as.character(ecoregionGroup))])
  bad <- survErg[px, on = "oldPG", nomatch = NULL][is.na(survErg) | survErg != ecoregionGroup]
  if (nrow(bad))
    stop("regenerate_LandR: ", data.table::uniqueN(bad$pixelIndex), " pixel(s) to plant ",
         "have surviving cohorts whose ecoregionGroup differs from ecoregionMap",
         call. = FALSE)
  checkPlantedTraits(px, mix, speciesEcoregion, currentTime)

  # one new pixel group per old group x ecoregionGroup x prescription
  maxPG <- max(c(0, pgv, cohortData$pixelGroup), na.rm = TRUE)
  keys <- unique(px[, c("oldPG", "ecoregionGroup", "prescription")])
  keys[, newPG := as.integer(maxPG) + seq_len(.N)]
  px <- keys[px, on = c("oldPG", "ecoregionGroup", "prescription")]

  # surviving cohorts of each new group: the rows of its old group
  survKey <- keys[oldPG > 0, list(pixelGroup = as.integer(oldPG), newPG)]
  surv <- cohortData[survKey, on = "pixelGroup", nomatch = NULL, allow.cartesian = TRUE]
  data.table::set(surv, j = "pixelGroup", value = surv$newPG)
  data.table::set(surv, j = "newPG", value = NULL)

  # planted cohorts of each new group
  pl <- mix[keys, on = "prescription", nomatch = NULL, allow.cartesian = TRUE]

  # a surviving same-species age-2 cohort gets the planted B added
  survKey2 <- data.table::fifelse(
    surv$age == 2L, paste(surv$pixelGroup, as.character(surv$speciesCode)), NA_character_)
  hit <- match(paste(pl$newPG, pl$speciesCode), survKey2)
  if (any(!is.na(hit))) {
    h <- !is.na(hit)
    addB <- tapply(pl$B[h], hit[h], sum)
    rowsHit <- as.integer(names(addB))
    newB <- surv$B[rowsHit] + addB
    data.table::set(surv, i = rowsHit, j = "B",
                    value = if (is.integer(surv$B)) as.integer(newB) else as.numeric(newB))
    pl <- pl[!h]
  }

  # new rows with cohortData's columns and classes
  newRows <- cohortData[rep(NA_integer_, nrow(pl))]
  data.table::set(newRows, j = "pixelGroup", value = pl$newPG)
  data.table::set(newRows, j = "ecoregionGroup", value = pl$ecoregionGroup)
  data.table::set(newRows, j = "speciesCode", value = pl$speciesCode)
  data.table::set(newRows, j = "age", value = 2L)
  data.table::set(newRows, j = "B", value = pl$B)
  for (col in intersect(c("mortality", "aNPPAct"), names(newRows)))
    data.table::set(newRows, j = col, value = 0L)

  newVals <- pgv
  newVals[px$pixelIndex] <- px$newPG
  oldPGs <- unique(px$oldPG)
  gone <- oldPGs[!oldPGs %in% newVals]
  outCD <- data.table::rbindlist(list(cohortData[!pixelGroup %in% gone], surv, newRows),
                                 use.names = TRUE)
  res <- mergeNewPixelGroups(outCD, newVals, keys$newPG)
  list(cohortData = res$cohortData,
       pixelGroupMap = terra::setValues(pixelGroupMap, res$vals))
}

# Merges the pixel groups created by this planting (`newPGs`) that are
# identical (same cohort rows over all columns except pixelGroup) to an
# existing group on the map, into that group's ID (the smallest, if several),
# or else to each other (smallest new ID). Existing groups are never relabelled
# or removed, even if identical to each other. Only existing groups with an
# age-2 cohort can match (every new group has one).
# Returns list(cohortData, vals) with `vals` the pixel group values.
mergeNewPixelGroups <- function(cohortData, vals, newPGs) {
  isNew <- cohortData$pixelGroup %in% newPGs
  cand <- unique(cohortData$pixelGroup[!isNew & !is.na(cohortData$age) &
                                         cohortData$age == 2])
  cand <- cand[!is.na(cand) & cand %in% vals]
  sub <- cohortData[pixelGroup %in% c(newPGs, cand)]
  gk <- pixelGroupKeys(sub)
  gk[, isNew := pixelGroup %in% newPGs]
  gk[, target := if (any(!isNew)) min(pixelGroup[!isNew]) else min(pixelGroup),
     by = "key"]
  remap <- gk[isNew & pixelGroup != target]
  if (!nrow(remap)) return(list(cohortData = cohortData, vals = vals))
  idx <- match(vals, remap$pixelGroup)
  hit <- !is.na(idx)
  vals[hit] <- remap$target[idx[hit]]
  list(cohortData = cohortData[!pixelGroup %in% remap$pixelGroup], vals = vals)
}

# One key per pixel group from its cohort rows over all columns except
# pixelGroup. Each column is first coded exactly (atomic columns by
# match(x, unique(x)); list elements by the hex of their XDR serialization, as
# disturbanceTable does internally), the per-column codes are combined into
# one integer code per distinct row state, and a group's key is its sorted
# row codes. Codes are integers joined by ",", so distinct cohort states can
# never get the same key. Returns data.table pixelGroup, key.
pixelGroupKeys <- function(cd) {
  cols <- setdiff(names(cd), "pixelGroup")
  if (!length(cols) || !nrow(cd)) {
    rc <- rep(1L, nrow(cd))
  } else {
    codes <- lapply(cols, function(nm) {
      x <- cd[[nm]]
      if (is.list(x))
        x <- vapply(x, function(e)
          paste(as.character(serialize(e, NULL, ascii = FALSE, xdr = TRUE)), collapse = ""),
          "")
      match(x, unique(x))
    })
    rc <- data.table::frankv(codes, ties.method = "dense")
  }
  data.table::data.table(pixelGroup = cd$pixelGroup, rc = rc)[
    , list(key = paste(sort(rc), collapse = ",")), by = "pixelGroup"]
}
