test_that("both engines find the same nearest centroids", {
  d <- blobs()
  C <- d$x[c(1, 50, 100, 150), ]
  a <- nearest_centroid(d$x, C, engine = "R")
  b <- nearest_centroid(d$x, C, engine = "cpp")
  brute <- apply(d$x, 1, function(p) which.min(colSums((t(C) - p)^2)))
  expect_identical(a$cluster, brute)
  expect_identical(b$cluster, brute)
  expect_equal(a$dist, b$dist, tolerance = 1e-10)
  expect_equal(cluster_mse(d$x, C), mean(b$dist))
})

test_that("invalid input is rejected", {
  x <- matrix(c(1, NA, 3, 4), ncol = 2)
  expect_error(nearest_centroid(x, x[1, , drop = FALSE]), "missing")
  expect_error(emeans(matrix(1:4, 2), k = 3), "between 1")
  expect_error(nearest_centroid(matrix(1:4, 2), matrix(1:3, 1)), "ncol")
})

test_that("C++ engine agrees with brute force for low and high dimension", {
  set.seed(11)
  for (d in c(1, 2, 3, 8, 9, 20)) {
    x <- matrix(rnorm(3000 * d), ncol = d)
    C <- matrix(rnorm(17 * d), ncol = d)
    a <- nearest_centroid(x, C, engine = "cpp")
    b <- nearest_centroid(x, C, engine = "R")
    expect_identical(a$cluster, b$cluster)
    expect_equal(a$dist, b$dist, tolerance = 1e-9)
  }
})

test_that("repeated low-dimensional fits run without memory errors", {
  # Regresión: Accelerate dgemm leía fuera de buffer con d = 2.
  set.seed(0)
  g <- 4 * as.matrix(expand.grid(0:4, 0:4))
  x <- g[sample.int(25, 20000, TRUE), ] + 0.6 * matrix(rnorm(40000), ncol = 2)
  for (s in 1:30) { set.seed(s); fit <- emeans(x, 25, nepochs = 5) }
  expect_true(all(is.finite(fit$centers)))
})
