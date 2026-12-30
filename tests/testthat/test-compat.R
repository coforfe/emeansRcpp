# Compatibilidad con stats::kmeans() y con las opciones de la referencia.

test_that("the result is a kmeans object with consistent sums of squares", {
  d <- blobs(600, seed = 8)
  set.seed(1)
  fit <- emeans(d$x, 3, nepochs = 3)
  expect_s3_class(fit, c("emeans", "kmeans"), exact = TRUE)
  for (nm in c("cluster", "centers", "totss", "withinss", "tot.withinss",
               "betweenss", "size", "iter", "ifault"))
    expect_true(nm %in% names(fit), info = nm)
  expect_equal(fit$totss, sum(scale(d$x, scale = FALSE)^2))
  expect_equal(fit$tot.withinss, sum((d$x - fitted(fit))^2))
  expect_equal(fit$betweenss, fit$totss - fit$tot.withinss)
  expect_identical(fit$size, tabulate(fit$cluster, 3))
  expect_identical(fitted(fit, "classes"), fit$cluster)
  expect_identical(fit$iter, 3L)
  expect_identical(predict(fit, d$x), unname(fit$cluster))
  expect_output(print(fit), "between_SS / total_SS")
})

test_that("k can be a matrix of initial centroids, as centers in kmeans()", {
  d <- blobs(400, seed = 9)
  set.seed(2); a <- emeans(d$x, d$centers, nepochs = 2)
  set.seed(2); b <- emeans(d$x, 3, nepochs = 2, init = d$centers)
  expect_equal(a$centers, b$centers)
})

test_that("fractional passes follow the reference plan", {
  expect_identical(emeans_recipe(1000, 4, 3, nepochs = 1.5)$epoch_rows, c(500, 1000))
  expect_identical(emeans_recipe(1000, 4, 3, nepochs = 0.5)$epoch_rows, 500)
  expect_identical(emeans_recipe(1000, 4, 3, nepochs = 2.25)$epoch_rows, c(1000, 250, 1000))
  expect_identical(emeans_recipe(10, 2, 3, nepochs = 0.25)$epoch_rows, 2)   # 2.5 -> 2 (al par)
  r <- emeans_recipe(1000, 4, 3, nepochs = 1.5, batch_size = 64)
  expect_identical(r$epoch_steps, c(8, 16))
  expect_identical(r$total_steps, 24)
  expect_error(emeans_recipe(1000, 4, 3, nepochs = 0), "positive")
  expect_error(emeans_recipe(10, 2, 3, nepochs = 0.01), "too small")
  d <- blobs(300, seed = 3)
  set.seed(4); fit <- emeans(d$x, 3, nepochs = 1.5)
  expect_identical(fit$iteration_stats$rows, c(150, 300))
  expect_length(fit$obj, 2)
})

test_that("spherical e-means returns unit centroids and similarities", {
  d <- blobs(500, seed = 5)
  u <- d$x / sqrt(rowSums(d$x^2))
  set.seed(6); fit <- emeans(u, 3, nepochs = 2, spherical = TRUE)
  expect_equal(unname(sqrt(rowSums(fit$centers^2))), rep(1, 3))
  p <- predict(fit, u, distance = TRUE)
  expect_true(all(p$distance <= 1 + 1e-12 & p$distance >= -1 - 1e-12))
  expect_identical(p$cluster, unname(fit$cluster))
  set.seed(6); fr <- emeans(u, 3, nepochs = 2, spherical = TRUE, engine = "R")
  expect_equal(fr$centers, fit$centers, tolerance = 1e-10)
  expect_error(emeans(d$x, 3, spherical = TRUE), "unit norm")
})

test_that("max_points_per_centroid trains on a subset", {
  d <- blobs(900, seed = 7)
  set.seed(8); fit <- emeans(d$x, 3, max_points_per_centroid = 50, final_assign = FALSE)
  expect_length(fit$train_rows, 150)
  expect_identical(sum(!is.na(fit$cluster)), 150L)
  set.seed(8); full <- emeans(d$x, 3, max_points_per_centroid = 50)
  expect_false(anyNA(full$cluster))
  expect_equal(full$centers, fit$centers)
  expect_error(emeans(d$x, 3, max_points_per_centroid = 0), ">= 1")
})

test_that("verbose reports the plan and every pass", {
  d <- blobs(200, seed = 1)
  set.seed(1)
  msgs <- testthat::capture_messages(emeans(d$x, 3, nepochs = 1.5, verbose = TRUE))
  expect_match(paste(msgs, collapse = ""), "Clustering 200 points in 4D")
  expect_match(paste(msgs, collapse = ""), "Epoch 1.5 / 1.5")
})

test_that("caller-driven training matches emeans()", {
  d <- blobs(600, seed = 11)
  set.seed(12); init <- d$x[sample.int(600, 3), ]
  set.seed(13); perms <- list(sample.int(600), sample.int(600))
  fixed <- list(name = "fixed", init = function(n, k) stop("unused"),
                perm = function(e, n) perms[[e + 1L]], unif = function(k) runif(k))
  set.seed(14); a <- emeans(d$x, init, nepochs = 2, rng = fixed)
  set.seed(14); s <- emeans_begin(600, init, nepochs = 2)
  expect_output(print(s), "e-means stream")
  for (p in 1:2) {
    done <- 0
    while (done < s$recipe$epoch_rows[p]) {
      b <- emeans_status(s)$expected_batch
      i <- perms[[p]][done + seq_len(b)]
      h <- b %/% 2
      emeans_accumulate(s, d$x[i[seq_len(h)], , drop = FALSE])   # el lote en dos trozos
      emeans_accumulate(s, d$x[i[-seq_len(h)], , drop = FALSE])
      emeans_update(s)
      done <- done + b
    }
    emeans_end_epoch(s)
  }
  b <- emeans_finalize(s)
  expect_s3_class(b, "emeans")
  expect_equal(unname(a$centers), b$centers, tolerance = 1e-12)
  expect_equal(a$obj, b$obj, tolerance = 1e-12)
  expect_identical(emeans_current_centroids(s), b$centers)
  expect_error(emeans_update(s), "emeans_finalize")
})

test_that("the caller-driven interface checks batch sizes", {
  d <- blobs(200, seed = 2)
  s <- emeans_begin(200, d$x[1:3, ], nepochs = 1, batch_size = 50)
  expect_error(emeans_update(s), "needs 50 rows")
  expect_error(emeans_accumulate(s, d$x[1:60, ]), "exceed")
  emeans_accumulate(s, d$x[1:50, ]); emeans_update(s)
  expect_error(emeans_end_epoch(s), "needs 200 rows")
  expect_error(emeans_finalize(s), "not finished")
})
