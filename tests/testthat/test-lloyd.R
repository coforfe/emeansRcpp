test_that("lloyd_kmeans matches stats::kmeans (Lloyd)", {
  d <- blobs(600, seed = 8)
  C0 <- d$x[c(1, 2, 3, 4), ]
  ours <- lloyd_kmeans(d$x, C0, iter = 20)
  ref <- suppressWarnings(stats::kmeans(d$x, C0, iter.max = 20, algorithm = "Lloyd"))
  expect_equal(unname(ours$centers), unname(ref$centers), tolerance = 1e-8)
  expect_true(all(diff(ours$mse) <= 1e-12))   # Lloyd nunca sube el MSE
})

test_that("k-means++ returns k distinct rows of x", {
  d <- blobs(300)
  set.seed(1)
  C <- kmeanspp_init(d$x, 3)
  expect_equal(dim(C), c(3L, 4L))
  expect_equal(nrow(unique(C)), 3L)
})
