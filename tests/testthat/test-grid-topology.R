test_that("RFgridTopology stores slots and round-trips via as.matrix", {
  g <- RFgridTopology(c(0, 1), c(0.5, 2), c(4L, 3L))
  expect_s4_class(g, "RFgridTopology")
  expect_equal(g@cellcentre.offset, c(0, 1))
  expect_equal(g@cellsize, c(0.5, 2))
  expect_equal(g@cells.dim, c(4L, 3L))

  m <- as.matrix(g)
  expect_equal(dim(m), c(3L, 2L))
  expect_equal(m[1, ], c(0, 1))
  expect_equal(m[2, ], c(0.5, 2))
  expect_equal(m[3, ], c(4, 3))

  g2 <- RandomFields:::convert2GridTopology(m)
  expect_equal(g2@cellcentre.offset, g@cellcentre.offset)
  expect_equal(g2@cellsize, g@cellsize)
  expect_equal(g2@cells.dim, g@cells.dim)
})

test_that("GridTopology2gridVectors works for RFgridTopology and matrix", {
  g <- RFgridTopology(c(0, 10), c(1, 2), c(3L, 2L))
  vecs <- RandomFields:::GridTopology2gridVectors(g)
  expect_equal(vecs[[1]], 0:2)
  expect_equal(vecs[[2]], c(10, 12))

  m <- rbind(c(0, 10), c(1, 2), c(3, 2))
  expect_equal(RandomFields:::GridTopology2gridVectors(m), vecs)
})

test_that("pointsToGridTopology accepts regular lattices and rejects irregular", {
  coords <- as.matrix(expand.grid(x = 0:2, y = c(0, 2)))
  g <- RandomFields:::pointsToGridTopology(coords)
  expect_s4_class(g, "RFgridTopology")
  expect_equal(g@cells.dim, c(3L, 2L))
  expect_equal(g@cellcentre.offset, c(0, 0))
  expect_equal(g@cellsize, c(1, 2))

  bad <- rbind(c(0, 0), c(1, 0), c(2.5, 0))
  expect_error(RandomFields:::pointsToGridTopology(bad), "regular")
})
