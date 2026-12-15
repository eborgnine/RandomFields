test_that("SpatRaster round trip through RFsimulate", {
  skip_if_not_installed("terra")

  RFoptions(seed = 0, spConform = TRUE)
  r <- terra::rast(nrows = 5, ncols = 5, xmin = 0, xmax = 5, ymin = 0, ymax = 5)
  terra::values(r) <- 1:25

  z <- RFsimulate(RMexp(), x = r)
  expect_true(inherits(z, "SpatRaster"))
  expect_equal(terra::res(z), terra::res(r))
  expect_equal(as.vector(terra::ext(z)), as.vector(terra::ext(r)))
  expect_equal(terra::nrow(z), terra::nrow(r))
  expect_equal(terra::ncol(z), terra::ncol(r))
})

test_that("sp2RF converts SpatVector and SpatRaster", {
  skip_if_not_installed("terra")

  r <- terra::rast(nrows = 3, ncols = 3, xmin = 0, xmax = 3, ymin = 0, ymax = 3)
  terra::values(r) <- 1:9
  sg <- sp2RF(r, param = list(n = 1, vdim = 1))
  expect_s4_class(sg, "RFspatialGridDataFrame")
  expect_equal(prod(sg@grid@cells.dim), 9L)

  v <- terra::vect(cbind(runif(4), runif(4)), type = "points",
                   atts = data.frame(variable1 = rnorm(4)))
  sp <- sp2RF(v, param = list(n = 1, vdim = 1))
  expect_s4_class(sp, "RFspatialPointsDataFrame")
  expect_equal(nrow(sp@coords), 4L)
})
