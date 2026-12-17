test_that("aggregateRasByDT accepts a resolution that is a multiple up to floating-point error", {
  ## MPB B (2026-12-17): rasterToMatch came back from terra::wrap()/unwrap() at 500.00000000000017 m (rspatial/terra#2269); the 30 km climate
  ## template made from it was "not integer multiples" of an exact 500 m raster (the DEM)
  ras <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 3000, ymin = 0, ymax = 3000,
                     crs = "EPSG:3400", vals = 1:36)
  drifted <- terra::rast(nrows = 6, ncols = 6, xmin = 0, xmax = 3000 * (1 + 4e-16), ymin = 0, ymax = 3000,
                         crs = "EPSG:3400")
  newRas <- terra::aggregate(drifted, fact = 3)
  expect_false(all(terra::res(newRas) / terra::res(ras) == 3))
  out <- aggregateRasByDT(ras, newRas, fn = sum)
  expect_equal(dim(out)[1:2], c(2, 2))
  expect_equal(sum(terra::values(out), na.rm = TRUE), sum(1:36))
  expect_error(aggregateRasByDT(ras, terra::rast(terra::ext(ras), resolution = 750, crs = "EPSG:3400"), fn = sum),
               "not integer multiples")
})
