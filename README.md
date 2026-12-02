# regenerate_LandR

A [SpaDES](https://spades.predictiveecology.org) module that replants LandR
cohorts after disturbance, following regeneration prescriptions.

## What it does

Each year, the module reads that year's `appliedDisturbances` (the applied
rows of the shared disturbance table, written by
[`disturbanceApply_LandR`](https://github.com/AllenLarocque/disturbanceApply_LandR)).
Every row must have `stage` `"applied"`: a planned row is not evidence that a
disturbance happened, so any other stage (or a missing one) stops the run,
with the number of such rows and the first of them.
Each applied row names a prescription in its `prescription` column (`NA`
means `"natural"`). For every disturbed pixel whose prescription plants
something, the module queues a planting in `plantingQueue`, due
`regenDelay` years after the disturbance. When a planting is due, the pixel
gets one new cohort of age 2 for each species with a share above 0 in the
prescription's species mix.

- Each planted cohort has `B = initialB` (LandR's convention, as in
  `LandR::plantNewCohorts()`; rounded to an integer, as LandR stores `B`),
  `mortality` and `aNPPAct` 0, and the pixel's `ecoregionGroup`. Any other
  `cohortData` column is `NA` for planted cohorts; no column is added.
- The shares decide which species are planted; they do not split `B`. LandR
  has no stem density, so the share values are kept in the prescription for
  growth models that can use them.
- Planted cohorts join the cohorts that survived on the pixel. If the pixel
  already has a cohort of the same species at age 2, the planted `B` is added
  to it rather than adding a second cohort.
- Planted pixels get new pixel groups: pixels with the same old pixel group,
  `ecoregionGroup` and prescription share one new group. Other pixels of the
  old group are not changed. A new group whose cohorts are identical (over all
  `cohortData` columns) to an existing group takes that group's number, and
  identical new groups are merged with each other. Existing groups and their
  pixels are never changed by this merge.
- `ecoregionMap` must have the same geometry as `pixelGroupMap` (extent, rows
  and columns, resolution and CRS, checked with `terra::compareGeom()`)
  before anything is planted; the two maps are read by cell index.
- The `ecoregionGroup` of a planted pixel's surviving cohorts must match
  `ecoregionMap`; if not, the run stops.
- When `speciesEcoregion` is in the simulation, every planted species must have
  traits for the pixel's `ecoregionGroup` in the rows `Biomass_core` uses that
  year (the latest `year` at or before the current year). If not, the run stops
  before planting, naming the prescription, its number of pixels and the
  missing species x ecoregionGroup combinations.
- If a queued pixel is disturbed again before its planting is due, the queued
  planting is dropped (a message gives the number of pixels); the new
  disturbance's prescription decides what regenerates there.
- If a pixel's applied rows in one year name more than one prescription, the
  last row's prescription is used, with a warning.
- A prescription id in `appliedDisturbances` that is not a row of
  `regenPrescriptions` stops the run, naming the id.

## The prescription table

`regenPrescriptions` is a `data.table` with one row per prescription, in the
format checked by `disturbanceTable::validateRegenPrescriptions()`:

| Column | Class | Meaning |
|---|---|---|
| `prescription` | character | Id, referred to by the `prescription` column of the disturbance table. Unique; a `"natural"` row is required. |
| `speciesMix` | list | Named numeric vector of species shares (LandR `speciesCode` names, shares summing to 1), or `numeric(0)` to plant nothing. In LandR, every species with share > 0 is planted at `initialB`. |
| `regenDelay` | integer | Years between the disturbance and the planting. |

Example:

```r
data.table::data.table(
  prescription = c("natural", "pl70sx30"),
  speciesMix = list(numeric(0), c(Pinu_con = 0.7, Pice_gla = 0.3)),
  regenDelay = c(0L, 0L))
```

With `initialB = 10`, `pl70sx30` plants `Pinu_con` and `Pice_gla`, each with
`B` 10 at age 2. The shares 0.7 and 0.3 are kept for growth models with stem
density; LandR does not use them.

The default, used when no module or user supplies the table (or it is
`NULL`), is the single `natural` row, so a run with the default plants
nothing. The table is checked at `init` and again in every replant event, so
a table set or changed by another module after `init` is checked too.

## What "natural" means

A prescription with an empty species mix (`numeric(0)`), including
`"natural"` and `NA` in the disturbance table, plants nothing and queues
nothing. `"natural"` is reserved: its row must have an empty species mix, or
the run stops. Regeneration on those pixels is left to the other modules of the run
(for example `Biomass_core`'s seed dispersal and resprouting).

## Natural regeneration after fire (optional)

With `postFireRegenPriority` set (default `NA`: no event), a yearly
`postFireRegen` event takes this year's applied rows whose `type` is in
`postFireTypes` (default `"wildfire"`) and regenerates their pixels the way
LandR does after a fire: serotiny and resprouting of the species that burned
there, by `LandR::doSerotiny()` and `LandR::doResprouting()`, with the new
cohorts added by `LandR::updateCohortData()`. These are the functions
`LandR::FireDisturbance()` (and so `Biomass_regeneration`) uses; this module
only calls them. The burned species and ages come from the rows'
`speciesCode` and `age` (one row per burned cohort, as
`disturbanceTable::recordBurn()` writes them), the ecoregion group from
`ecoregionMap`. The event also appends the burned pixels to LandR's
`treedFirePixelTableSinceLastDisp` (as `FireDisturbance()` does), which
`Biomass_core`'s dispersal reads.

The burned cohorts must already be gone (pixel group 0) when the event runs,
for example removed by `disturbanceApply_LandR`'s fire event
(`fireApplyPriority`) at a lower priority; the event stops otherwise. A pixel
where nothing regenerates stays empty. This differs from
`LandR::FireDisturbance()`, which keeps the old cohorts on burned pixels in a
year when no pixel regenerates. Where regeneration succeeds, the cohorts are
the same as `FireDisturbance()`'s (a test checks this).

Set `postFireRegenPriority` after the fire rows are written and their cohorts
removed, and before the next growth event. Fire rows reach the replant event
only in the fire year, before they exist, so they are never planted: fire
regeneration is natural.

`species`, `speciesEcoregion` and `sufficientLight` (from the LandR data
preparation modules) are needed only by this event; `inactivePixelIndex` is
used if present.

## Event priority: after apply, before growth

The replant event runs every year from `start(sim)` at priority
`replantPriority` (default 3.5). Within a year the order must be:

planner events < apply event (3) < `replantPriority` < 5

where 5 is `Biomass_core`'s `Dispersal` event (its `mortalityAndGrowth` event
is 6). Planting therefore sees the cohorts after that year's disturbances and
before that year's growth. A warning is given when `replantPriority` is 5 or
more.

## Initialisation order

Event priorities order the yearly events; they do not order the modules'
`init` events, which SpaDES derives from the objects modules expect and create.
This module expects and creates `cohortData` and `pixelGroupMap`, which makes
dependency cycles with the LandR modules. Its `loadOrder` metadata puts its
init after `Biomass_borealDataPrep` and `Biomass_core` (names not in a run are
ignored).

That metadata cannot fix the order of other modules. With a harvest planner
that reads `cohortData` and writes the disturbance table, the cycles run
through the planner and modules such as `Biomass_yieldTables` and `thlbBC`,
and SpaDES drops the edges that would have put them after
`Biomass_borealDataPrep`; their inits then run before `cohortData` exists. In
such a project set the module order explicitly (`simInit(loadOrder =)`, or
`loadOrder` in the `setupProject()` output): the LandR data preparation modules
first, then `Biomass_core`, the modules that read its outputs in their init,
the planner, `disturbanceApply_LandR` and this module. The
[harvestIntegration](https://github.com/AllenLarocque/harvestIntegration)
project's `global.R` is a working example.

## `initialB` and `Biomass_core`'s `minCohortBiomass`

`Biomass_core` removes cohorts with less biomass than its `minCohortBiomass`
parameter (default 9) before they grow. Keep `initialB` (default 10) at or
above it, or the planted cohorts are removed in the year they are planted.
`initialB` must be at least 1.

## The planting queue

`plantingQueue` holds the plantings not yet due. It is not saved with the
yearly disturbance-table files, so a run restarted from scratch loses pending
plantings. To resume, supply `plantingQueue` as an input; rows already
overdue are planted in the first replant event. A supplied queue is checked
at `init`: `pixelIndex`, `dueYear` and `disturbedYear` must be finite whole
numbers (factors are refused), `prescription` must be character, one row per
pixel. A row naming a prescription missing from `regenPrescriptions` stops
the run; a row naming a prescription that plants nothing (such as
`"natural"`) is dropped with a message.

## Ecoregion groups

The `ecoregionGroup` of planted cohorts is read from `ecoregionMap`, the
categorical map made by `LandR::makeEcoregionMap()` in
`Biomass_borealDataPrep`: its levels table maps each map value (first column,
`ID`) to an `ecoregionGroup`. This is the lookup `Biomass_core` itself uses.

## Relation to `LandR::plantNewCohorts()`

The module follows `LandR::plantNewCohorts()`'s conventions for planted
cohorts (age 2, `B = initialB`, `mortality` and `aNPPAct` 0) but does not call
it, and does not depend on the LandR package:
`plantNewCohorts()` does not assign pixel groups (it takes them from
`pixelGroupMap`, where pixels emptied by a clearcut are 0), needs a
`Provenance` column, adds `mortality`
and `aNPPAct` columns to a cohort table that lacks them, and adds a second row
next to an existing same-species age-2 cohort. Building the rows here keeps `cohortData`'s columns
unchanged, so no temporary `Provenance` column is ever added.

## Parameters

| Parameter | Class | Default | Description |
|---|---|---|---|
| `replantPriority` | numeric | `3.5` | Priority of the yearly replant event (see above). |
| `initialB` | numeric | `10` | Biomass (g/m2) of each planted cohort (at least 1; keep it at or above `Biomass_core`'s `minCohortBiomass`). |
| `postFireRegenPriority` | numeric | `NA` | `NA`: no post-fire event. A number: priority of the yearly post-fire event (see above); above `replantPriority`. |
| `postFireTypes` | character | `"wildfire"` | Disturbance types the post-fire event treats as fire. |
| `.useCache` | logical | `FALSE` | Not used by the events. |

## Inputs and outputs

Inputs: `appliedDisturbances`, `regenPrescriptions`, `cohortData`,
`pixelGroupMap`, `ecoregionMap`, and optionally `plantingQueue` (to resume)
and `speciesEcoregion` (to check planted species before planting). Outputs: `cohortData`, `pixelGroupMap`, `regenPrescriptions` (as validated), and
`plantingQueue` (`pixelIndex` integer, `prescription` character, `dueYear`
integer, `disturbedYear` integer).

The post-fire event also reads `species`, `sufficientLight`,
`inactivePixelIndex` (optional) and `treedFirePixelTableSinceLastDisp`, and
writes `treedFirePixelTableSinceLastDisp`.

## Tests

From the repository root:

```r
testthat::test_dir("tests/testthat")
```

## Licence

GPL-3; see `LICENSE`.
