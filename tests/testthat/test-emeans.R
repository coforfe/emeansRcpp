test_that("e-means recovers well separated groups", {
  d <- blobs()
  set.seed(3)
  fit <- emeans(d$x, k = 3, nepochs = 5, init = d$centers + 0.5)
  expect_s3_class(fit, "emeans")
  expect_equal(sort(fit$size), sort(as.integer(table(d$lab))))
  expect_lt(max(abs(fit$centers - d$centers)), 0.3)
  expect_identical(predict(fit, d$x), fit$cluster)
})

test_that("R and C++ engines give the same result with the same random numbers", {
  d <- blobs(800, seed = 2)
  set.seed(10); a <- emeans(d$x, 5, nepochs = 3, engine = "R")
  set.seed(10); b <- emeans(d$x, 5, nepochs = 3, engine = "cpp")
  expect_equal(a$centers, b$centers, tolerance = 1e-10)
  expect_identical(a$cluster, b$cluster)
})

test_that("closing step is the mean of the last-pass assignments", {
  d <- blobs(500, seed = 4)
  set.seed(5)
  fit <- emeans(d$x, 4, nepochs = 2)
  lp <- fit$last_pass_cluster
  means <- rowsum(d$x, lp) / as.vector(table(lp))
  expect_equal(unname(fit$centers[sort(unique(lp)), ]), unname(means),
               tolerance = 1e-10)
})

test_that("dead clusters are revived when d > 2", {
  d <- blobs(900, seed = 6)
  init <- rbind(d$x[1:3, ], matrix(100, 3, 4))   # 3 centroides lejos de todo
  set.seed(7)
  fit <- emeans(d$x, 6, nepochs = 3, init = init, batch_size = 64)
  expect_gt(fit$n_splits, 0)
  expect_true(all(fit$size > 0))
  set.seed(7)
  off <- emeans(d$x, 6, nepochs = 3, init = init, batch_size = 64,
                unused_threshold = 0)
  expect_identical(off$n_splits, 0L)
  expect_lt(cluster_mse(d$x, fit$centers), cluster_mse(d$x, off$centers))
})

test_that("e-means does not modify the user's random seed unexpectedly", {
  d <- blobs(300)
  set.seed(42); r1 <- runif(1)
  set.seed(42); invisible(emeans(d$x, 3, nepochs = 1, init = d$x[1:3, ],
                                 rng = list(name = "fixed",
                                            init = function(n, k) 1:k,
                                            perm = function(e, n) seq_len(n),
                                            unif = function(k) rep(0.5, k))))
  expect_identical(runif(1), r1)
})
