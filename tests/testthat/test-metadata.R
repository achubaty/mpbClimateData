## The module's metadata is its public contract: a project using this module binds to these
## object names and classes. These are CHARACTERIZATION tests -- they pin today's contract
## so that a change to it has to be deliberate. When a change is intended, update this file
## in the same commit and bump the module version to match.

test_that("module metadata parses", {
  md <- SpaDES.core::moduleMetadata(module = moduleName, path = modulePath)
  expect_type(md, "list")
  expect_identical(md$name, moduleName)
})

test_that("inputs are the expected names and classes", {
  md <- SpaDES.core::moduleMetadata(module = moduleName, path = modulePath)
  inputs <- stats::setNames(md$inputObjects$objectClass, md$inputObjects$objectName)
  expect_identical(
    inputs[order(names(inputs))],
    c(climateMapFiles     = "character",
      climateMapRandomize = "list",
      climateMapRandomize = "logical",
      rasterToMatch       = "RasterLayer",
      standAgeMap         = "RasterLayer",
      studyArea           = "SpatialPolygons")
  )
})

test_that("outputs are the expected names and classes", {
  md <- SpaDES.core::moduleMetadata(module = moduleName, path = modulePath)
  outputs <- stats::setNames(md$outputObjects$objectClass, md$outputObjects$objectName)
  expect_identical(
    outputs[order(names(outputs))],
    c(climateSuitabilityMaps = "RasterStack",
      growthCovariateStacks  = "list",
      windDirStack           = "RasterStack",
      windSpeedStack         = "RasterStack")
  )
})

test_that("parameters are the expected names", {
  md <- SpaDES.core::moduleMetadata(module = moduleName, path = modulePath)
  expect_identical(
    sort(md$parameters$paramName),
    c(".maxMemory", ".plotInitialTime", ".plotInterval", ".plots",
      ".saveInitialTime", ".saveInterval", ".tempdir", ".useCache",
      "climateScenario", "cloudCacheFileIDs", "cloudCacheFolderID",
      "growthCovariateResolution", "growthCovariates", "growthCovariateYears",
      "suitabilityIndex", "usePrerun", "windMonths")
  )
})

test_that("parameters have the expected classes and defaults", {
  md <- SpaDES.core::moduleMetadata(module = moduleName, path = modulePath)
  p <- md$parameters
  classes <- stats::setNames(vapply(p$paramClass, paste, "", collapse = "/"), p$paramName)
  expect_identical(
    classes[order(names(classes))],
    c(`.maxMemory` = "numeric",
      `.plotInitialTime` = "numeric",
      `.plotInterval` = "numeric",
      `.plots` = "character",
      `.saveInitialTime` = "numeric",
      `.saveInterval` = "numeric",
      `.tempdir` = "character",
      `.useCache` = "logical",
      `climateScenario` = "character",
      `cloudCacheFileIDs` = "character",
      `cloudCacheFolderID` = "character",
      `growthCovariateResolution` = "numeric",
      `growthCovariates` = "character",
      `growthCovariateYears` = "integer",
      `suitabilityIndex` = "character",
      `usePrerun` = "logical",
      `windMonths` = "integer")
  )

  default <- function(name) p$default[[match(name, p$paramName)]]
  expect_identical(default(".maxMemory"), 6e+10)
  expect_identical(as.vector(default(".plotInitialTime")), 0)
  expect_true(is.na(default(".plotInterval")))
  expect_identical(default(".plots"), "screen")
  expect_true(is.na(default(".saveInitialTime")))
  expect_true(is.na(default(".saveInterval")))
  expect_null(default(".tempdir"))
  expect_identical(default(".useCache"), FALSE)
  expect_identical(default("climateScenario"), "RCP45")
  expect_identical(default("cloudCacheFileIDs"), c("08cbf5d4fa5d122a", "8c6f0c4965370cf3", "b74daa01256a65a2", "5c958db389b8ff6f"))
  expect_identical(default("cloudCacheFolderID"), "1225VXvtkHdkhLgQbl_CUd-6aVYOy9OD7")
  expect_identical(default("growthCovariateResolution"), 5000)
  expect_identical(default("growthCovariates"), NA_character_)
  expect_identical(default("growthCovariateYears"), NA_integer_)
  expect_identical(default("suitabilityIndex"), "R")
  expect_identical(default("usePrerun"), TRUE)
  expect_identical(default("windMonths"), 7L)
})
