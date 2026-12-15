test_that("RFsimulate on RFgridTopology returns RFspatialGridDataFrame", {
  RFoptions(seed = 0, spConform = TRUE)
  x <- RFgridTopology(c(0, 0), c(0.5, 0.5), c(4L, 4L))
  z <- RFsimulate(RMexp(), x = x)
  expect_s4_class(z, "RFspatialGridDataFrame")
  expect_equal(nrow(coordinates(z)), 16L)
  expect_equal(dimensions(z), 2)
})

test_that("RFsimulate on points returns RFspatialPointsDataFrame", {
  RFoptions(seed = 0, spConform = TRUE)
  coords <- cbind(runif(10), runif(10))
  z <- RFsimulate(RMexp(), x = coords)
  expect_s4_class(z, "RFspatialPointsDataFrame")
  expect_equal(nrow(coordinates(z)), 10L)
})

test_that("spConform=FALSE returns an array/vector", {
  RFoptions(seed = 0, spConform = FALSE)
  x <- RFgridTopology(c(0, 0), c(1, 1), c(3L, 3L))
  z <- RFsimulate(RMexp(), x = x)
  expect_true(is.numeric(z) || is.array(z))
  expect_false(is(z, "RFsp"))
  RFoptions(spConform = TRUE)
})
