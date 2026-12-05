# Helpers of the post-fire event (postFireRegenPriority). The regeneration
# itself is LandR's: LandR::doSerotiny(), LandR::doResprouting() and
# LandR::updateCohortData(), called as LandR::FireDisturbance() calls them.

# Stops on bad post-fire parameters (NA priority: no event, nothing checked).
checkPostFireParams <- function(postFireRegenPriority, replantPriority, postFireTypes) {
  if (length(postFireRegenPriority) != 1L ||
      !(is.numeric(postFireRegenPriority) || is.na(postFireRegenPriority)))
    stop("regenerate_LandR: postFireRegenPriority must be NA or a single number", call. = FALSE)
  if (is.na(postFireRegenPriority)) return(invisible(NULL))
  if (postFireRegenPriority <= replantPriority)
    stop("regenerate_LandR: postFireRegenPriority (", postFireRegenPriority, ") must be ",
         "above replantPriority (", replantPriority, ")", call. = FALSE)
  if (!is.character(postFireTypes) || !length(postFireTypes) || anyNA(postFireTypes))
    stop("regenerate_LandR: postFireTypes must be a character vector without NA", call. = FALSE)
  invisible(NULL)
}

# Post-fire regeneration of the pixels of `fire` (applied rows of this year):
# the species and ages of the cohorts that burned (the rows' speciesCode and
# age) regenerate by serotiny and resprouting as in LandR::FireDisturbance().
# The burned cohorts must already be removed (pixel group 0), as
# disturbanceApply_LandR's fire event does; pixels where nothing regenerates
# stay empty. Each burned pixel is its own group in the LandR calls (the rows
# have no pixel group), which gives the same pixel x species draws as
# FireDisturbance(); updateCohortData() gives the new pixel groups.
# Returns list(cohortData, pixelGroupMap, burnedPixels, regenerated) where
# regenerated is LandR's postFirePixelCohortData (one row per pixel and
# species that regenerated, with type "serotiny" or "resprouting").
postFireRegeneration <- function(fire, cohortData, pixelGroupMap, ecoregionMap, species,
                                 speciesEcoregion, sufficientLight, inactivePixelIndex = NULL,
                                 currentTime, successionTimestep = 10L) {
  for (nm in c("species", "speciesEcoregion", "sufficientLight"))
    if (is.null(get(nm)))
      stop("regenerate_LandR: the post-fire event needs ", nm, call. = FALSE)
  checkEcoregionMapGeometry(ecoregionMap, pixelGroupMap)
  year <- as.integer(currentTime)
  burnedPixels <- sort(unique(as.integer(fire$pixelIndex)))
  if (length(inactivePixelIndex))
    burnedPixels <- setdiff(burnedPixels, inactivePixelIndex)
  pgv <- terra::values(pixelGroupMap, mat = FALSE)
  if (any(!is.na(pgv[burnedPixels]) & pgv[burnedPixels] != 0))
    stop("regenerate_LandR: burned pixels still have cohorts in the post-fire event; the ",
         "event that writes the fire rows must remove them first (e.g. ",
         "disturbanceApply_LandR's fireApplyPriority, at a lower priority)", call. = FALSE)
  burnedPixels <- burnedPixels[!is.na(pgv[burnedPixels])]
  none <- list(cohortData = cohortData, pixelGroupMap = pixelGroupMap,
               burnedPixels = burnedPixels, regenerated = NULL)
  if (!length(burnedPixels)) return(none)

  # the burned cohorts, as FireDisturbance()'s burnedPixelCohortData
  burned <- data.table::as.data.table(fire)[
    !is.na(speciesCode) & pixelIndex %in% burnedPixels,
    list(pixelIndex = as.integer(pixelIndex), speciesCode = as.character(speciesCode),
         age = as.integer(age))]
  if (!nrow(burned)) return(none)
  erg <- pixelEcoregionGroups(ecoregionMap, burned$pixelIndex)$ecoregionGroup
  ergLevels <- levels(cohortData$ecoregionGroup)
  burned[, `:=`(pixelGroup = pixelIndex, burnTime = year,
                ecoregionGroup = if (is.null(ergLevels)) erg else factor(erg, levels = ergLevels),
                sumB = 0, siteShade = 0)]
  if (is.factor(species$speciesCode))
    burned[, speciesCode := factor(speciesCode, levels = levels(species$speciesCode))]
  data.table::setkey(burned, speciesCode)
  treed <- data.table::data.table(pixelIndex = burnedPixels, pixelGroup = burnedPixels,
                                  burnTime = year)

  # FireDisturbance()'s empty postFirePixelCohortData
  post <- data.table::as.data.table(cohortData)[0, ]
  post[, pixelIndex := integer()]
  for (nm in intersect(c("age", "B", "mortality", "aNPPAct", "sumB"), names(post)))
    data.table::set(post, j = nm, value = NULL)

  sero <- LandR::doSerotiny(burnedPixelCohortData = burned, species = species,
                            currentTime = year, treedFirePixelTableSinceLastDisp = treed,
                            sufficientLight = sufficientLight,
                            speciesEcoregion = speciesEcoregion, calibrate = FALSE,
                            postFirePixelCohortData = post, postFireRegenSummary = NULL)
  resp <- LandR::doResprouting(serotinyPixel = sero$serotinyPixel,
                               treedFirePixelTableSinceLastDisp = treed,
                               burnedPixelCohortData = burned,
                               postFirePixelCohortData = sero$postFirePixelCohortData,
                               currentTime = year, species = species,
                               sufficientLight = sufficientLight, calibrate = FALSE,
                               postFireRegenSummary = NULL)
  regen <- resp$postFirePixelCohortData
  if (!NROW(regen) || is.null(resp$serotinyResproutSuccessPixels)) return(none)

  out <- LandR::updateCohortData(
    newPixelCohortData = data.table::copy(regen), cohortData = data.table::copy(cohortData),
    pixelGroupMap = pixelGroupMap, currentTime = year,
    speciesEcoregion = data.table::copy(speciesEcoregion),
    cohortDefinitionCols = LandR::cohortDefinitionCols(),
    treedFirePixelTableSinceLastDisp = data.table::copy(treed),
    successionTimestep = successionTimestep)
  pgm <- out$pixelGroupMap
  pgm[] <- as.integer(terra::values(pgm, mat = FALSE))
  list(cohortData = out$cohortData, pixelGroupMap = pgm, burnedPixels = burnedPixels,
       regenerated = regen)
}

# LandR's treedFirePixelTableSinceLastDisp with this year's burned pixels
# appended (pixel groups of all rows read from the current map), as
# LandR::FireDisturbance() returns it. NULL `tbl` starts an empty table.
appendTreedFirePixels <- function(tbl, burnedPixels, pixelGroupMap, year) {
  if (is.null(tbl))
    tbl <- data.table::data.table(pixelIndex = integer(0), pixelGroup = integer(0),
                                  burnTime = numeric(0))
  pgv <- as.integer(terra::values(pixelGroupMap, mat = FALSE))
  tbl <- data.table::copy(tbl)
  tbl[, pixelGroup := pgv[pixelIndex]]
  new <- data.table::data.table(pixelIndex = as.integer(burnedPixels),
                                pixelGroup = pgv[burnedPixels], burnTime = year)
  data.table::rbindlist(list(tbl, new), use.names = TRUE)
}
