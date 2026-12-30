test_that("scaling laws reproduce the reference recipe", {
  # Valores de faiss NumpyEmeans (n = 1e5, k = 256, d = 64): throughput law.
  r <- emeans_recipe(1e5, 256, 64, nepochs = 3)
  expect_identical(r$batch_law, "throughput")
  expect_identical(r$batch_size, 4096L)
  expect_equal(r$alpha0, 0.8244 * 256^-0.4617 * 4096^0.9003 * 1e5^-0.4498 * 3^-0.1057)
  expect_equal(r$total_steps, 3 * ceiling(1e5 / 4096))
  # Baja dimensión: ley quality y sin revival en d <= 2.
  r2 <- emeans_recipe(3000, 6, 2, nepochs = 3)
  expect_identical(r2$batch_law, "quality")
  expect_identical(r2$tau, 0)
  expect_identical(emeans_recipe(3000, 6, 3)$tau, 0.1)
  # El paso se recorta a [1e-4, 1].
  expect_lte(emeans_recipe(1e5, 16, 64, nepochs = 10)$alpha0, 1)
  expect_identical(emeans_recipe(100, 4, 3, batch_size = 1000)$batch_size, 100L)
})

test_that("cosine schedule goes from alpha0 to 10 % of alpha0", {
  a <- emeans_alpha(0.5, 0:10, 10)
  expect_equal(a[1], 0.5)
  expect_equal(a[11], 0.05)
  expect_true(all(diff(a) <= 0))
})
