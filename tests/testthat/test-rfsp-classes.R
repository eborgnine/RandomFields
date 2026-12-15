test_that("1D RFgridDataFrame and RFpointsDataFrame construct without sp", {
  expect_false("package:sp" %in% search())

  g <- RFgridTopology(0, 1, 5L)
  df <- RFgridDataFrame(data = 1:5, grid = g, RFparams = list(n = 1, vdim = 1))
  expect_s4_class(df, "RFgridDataFrame")
  expect_equal(dimensions(df), 1)
  expect_equal(as.vector(coordinates(df)), 0:4)

  pts <- RFpointsDataFrame(data = 1:3, coords = matrix(c(0, 1, 2), ncol = 1),
                           RFparams = list(n = 1, vdim = 1))
  expect_s4_class(pts, "RFpointsDataFrame")
  expect_equal(dimensions(pts), 1)
  expect_equal(as.vector(coordinates(pts)), c(0, 1, 2))
})

test_that("RFspatialGridDataFrame and RFspatialPointsDataFrame construct", {
  g <- RFgridTopology(c(0, 0), c(1, 1), c(2L, 3L))
  data <- data.frame(variable1 = 1:6)
  sg <- RFspatialGridDataFrame(grid = g, data = data,
                               RFparams = list(n = 1, vdim = 1))
  expect_s4_class(sg, "RFspatialGridDataFrame")
  expect_equal(dimensions(sg), 2)
  expect_equal(nrow(coordinates(sg)), 6L)
  expect_true(is.matrix(sg@bbox))
  expect_true(is.character(sg@crs))

  coords <- cbind(runif(5), runif(5))
  sp <- RFspatialPointsDataFrame(coords = coords,
                                 data = data.frame(variable1 = rnorm(5)),
                                 RFparams = list(n = 1, vdim = 1))
  expect_s4_class(sp, "RFspatialPointsDataFrame")
  expect_equal(dimensions(sp), 2)
  expect_equal(coordinates(sp), coords)
})

test_that("grid/points coercion and cbind work", {
  g <- RFgridTopology(c(0, 0), c(1, 1), c(2L, 2L))
  data <- data.frame(variable1 = 1:4)
  sg <- RFspatialGridDataFrame(grid = g, data = data,
                               RFparams = list(n = 1, vdim = 1))
  pts <- as(sg, "RFspatialPointsDataFrame")
  expect_s4_class(pts, "RFspatialPointsDataFrame")
  expect_equal(nrow(pts@coords), 4L)

  sg2 <- as(pts, "RFspatialGridDataFrame")
  expect_s4_class(sg2, "RFspatialGridDataFrame")
  expect_equal(sg2@grid@cells.dim, c(2L, 2L))

  combined <- cbind(sg, sg)
  expect_equal(ncol(combined@data), 2L)
  expect_equal(combined@crs, sg@crs)
})

test_that("sp2RF rejects Spatial-like objects and accepts RFsp", {
  fake <- structure(list(), class = "Spatial")
  expect_error(sp2RF(fake), "sp")

  g <- RFgridTopology(0, 1, 3L)
  df <- RFgridDataFrame(data = 1:3, grid = g, RFparams = list(n = 1, vdim = 1))
  out <- sp2RF(df, param = list(n = 1, vdim = 1))
  expect_s4_class(out, "RFgridDataFrame")
  expect_equal(out@.RFparams$n, 1)
})
