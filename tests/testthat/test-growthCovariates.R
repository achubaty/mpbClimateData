test_that("growthCovariateStacks rejects unknown covariates before calling BioSIM", {
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 2000, ymin = 0, ymax = 2000, crs = "EPSG:3400", vals = 1)
  expect_error(growthCovariateStacks(r, r, c("cold_tolerance", "rain"), 1000, 2010:2011),
               "growthCovariates must be among cold_tolerance, smi; got rain")
})

test_that("growthCovariateStacks stops when no cell has both a value and an elevation", {
  r <- terra::rast(nrows = 4, ncols = 4, xmin = 0, xmax = 2000, ymin = 0, ymax = 2000, crs = "EPSG:3400", vals = 1)
  dem <- terra::rast(r, vals = NA_real_)
  expect_error(growthCovariateStacks(r, dem, "smi", 1000, 2010:2011), "no cell of rasterToMatch")
})

test_that("each growthCovariates value names a BioSIM model and its output column", {
  expect_setequal(names(growthCovariateModels), c("cold_tolerance", "smi"))
  for (m in growthCovariateModels) expect_named(m, c("model", "column"))
})
