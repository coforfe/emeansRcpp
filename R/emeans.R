#' e-means clustering
#'
#' Mini-batch k-means in which every cluster keeps an exponential moving
#' average (EMA) of its mass \eqn{N_j} and of the sum of its points
#' \eqn{S_j}; the centroid is \eqn{c_j = S_j / N_j}. After assigning a batch
#' with \eqn{n_j} points of sum \eqn{s_j} to cluster \eqn{j},
#' \deqn{N_j \leftarrow \gamma N_j + (1-\gamma) n_j,\qquad
#'       S_j \leftarrow \gamma S_j + (1-\gamma) s_j,}
#' with \eqn{\alpha = 1-\gamma} following a cosine schedule
#' ([emeans_alpha()]). Every 5 batches, clusters whose mass falls below
#' `unused_threshold` times the mean are revived by splitting heavy clusters.
#' The returned centroids are the means of the points assigned to them in the
#' last pass. Batch size and initial step come from scaling laws
#' ([emeans_recipe()]).
#'
#' The result is also a [stats::kmeans()] object: `cluster`, `centers`,
#' `totss`, `withinss`, `tot.withinss`, `betweenss`, `size`, `iter` and
#' `ifault` have the same meaning, so [fitted()] and code written for
#' `kmeans()` work unchanged. The options of the reference implementation
#' (`NumpyEmeans` in 'Faiss') are all available: fractional passes,
#' `spherical`, `max_points_per_centroid`, `verbose`, the moving-pass
#' objective `obj` and `iteration_stats`; [emeans_begin()] gives its
#' caller-driven interface.
#'
#' @param x Numeric matrix or data frame (\eqn{n \times d}), without missing
#'   values.
#' @param k Number of clusters, or a \eqn{k \times d} matrix of initial
#'   centroids (like `centers` in [stats::kmeans()]).
#' @param nepochs Number of passes over the data (\eqn{T}). Fractions such as
#'   `1.5` are allowed (see [emeans_recipe()]).
#' @inheritParams emeans_recipe
#' @param init Optional \eqn{k \times d} matrix of initial centroids. By
#'   default, `k` distinct rows of the training data chosen at random.
#' @param spherical If `TRUE`, spherical e-means: the rows of `x` must have
#'   unit norm, points go to the centroid with the largest inner product
#'   (cosine similarity) and the centroids are unit vectors.
#' @param max_points_per_centroid If set and `nrow(x)` exceeds
#'   `max_points_per_centroid * k`, train on a random subset of that many rows
#'   (as `faiss.Kmeans`). The final assignment still covers every row.
#' @param final_assign If `TRUE` (default), assign every row of `x` to the
#'   returned centroids, so `cluster`, `size` and `withinss` describe them, as
#'   in [stats::kmeans()]. If `FALSE`, `cluster` holds the labels of the last
#'   pass (rows outside the training subset are `NA`), as the reference
#'   implementation returns.
#' @param rng Source of random numbers, see [rng_r()].
#' @param engine `"cpp"` (default, fast) or `"R"` (base R, for teaching).
#'   Both run the same algorithm.
#' @param threads OpenMP threads for `engine = "cpp"`; `NULL` uses
#'   `getOption("emeansRcpp.threads")` or the OpenMP default.
#' @param verbose Print the plan and the objective of each pass.
#' @param trace_every Keep a copy of the centroids every `trace_every`
#'   batches (0 = none).
#' @return An object of class `c("emeans", "kmeans")`: a list with the
#'   components of [stats::kmeans()] (`cluster`, `centers`, `totss`,
#'   `withinss`, `tot.withinss`, `betweenss`, `size`, `iter` = passes,
#'   `ifault` = 0) and also `last_pass_cluster` (labels assigned during the
#'   last pass), `obj` (moving-pass objective of each pass, as in the
#'   reference), `iteration_stats` (per pass: rows, `obj`, `mse`, `time`,
#'   `imbalance_factor`, `nsplit`), `steps` (per update: step, `alpha`,
#'   `batch_mse`, `nsplit`), `snapshots`, `recipe`, `n_splits` (revived
#'   clusters), `train_rows` (rows used for training; `NULL` = all),
#'   `spherical`, `time` (training seconds), `engine` and `rng`. With
#'   `spherical = TRUE`, `withinss` and `totss` are still squared Euclidean
#'   sums (for unit vectors \eqn{\lVert x - c\rVert^2 = 2 - 2\cos}).
#' @references Bessa, S. et al. (2026). e-means: outperforming k-means (in
#'   one-tenth the epochs). arXiv:2611.09501.
#' @seealso [emeans_begin()] for data supplied in chunks, [lloyd_kmeans()],
#'   [stats::kmeans()]
#' @examples
#' set.seed(1)
#' x <- rbind(matrix(rnorm(400, 0), ncol = 2), matrix(rnorm(400, 6), ncol = 2))
#' fit <- emeans(x, k = 2, nepochs = 3, threads = 1)
#' fit
#' fit$centers
#' fit$betweenss / fit$totss          # as with kmeans()
#' head(fitted(fit, "classes"))
#' table(predict(fit, x, threads = 1))
#' @export
## ---- emeans ----
emeans <- function(x, k, nepochs = 5, batch_size = NULL, alpha0 = NULL,
                   batch_law = c("auto", "throughput", "quality"),
                   unused_threshold = NULL, init = NULL, spherical = FALSE,
                   max_points_per_centroid = NULL, final_assign = TRUE,
                   rng = rng_r(), engine = c("cpp", "R"), threads = NULL,
                   verbose = FALSE, trace_every = 0) {
  batch_law <- match.arg(batch_law); engine <- match.arg(engine)
  x <- as_data_matrix(x)
  n <- nrow(x); d <- ncol(x)
  if (is.matrix(k) || is.data.frame(k)) {           # k = centroides, como kmeans()
    init <- as_data_matrix(k, "k"); k <- nrow(init)
  }
  k <- suppressWarnings(as.integer(k))
  if (length(k) != 1L || is.na(k) || k < 1L || k > n)
    stop("`k` must be between 1 and nrow(x).", call. = FALSE)
  if (!is.null(init)) {
    init <- as_data_matrix(init, "init")
    if (nrow(init) != k || ncol(init) != d)
      stop("`init` must be a k x ncol(x) matrix.", call. = FALSE)
  }
  if (spherical) check_unit_rows(x)
  t0 <- proc.time()[["elapsed"]]           # el tiempo incluye la preparación

  # Subconjunto de entrenamiento (max_points_per_centroid, como faiss.Kmeans).
  keep <- NULL
  if (!is.null(max_points_per_centroid)) {
    mppc <- suppressWarnings(as.integer(max_points_per_centroid))
    if (length(mppc) != 1L || is.na(mppc) || mppc < 1L)
      stop("`max_points_per_centroid` must be >= 1 or NULL.", call. = FALSE)
    limit <- as.numeric(mppc) * k
    if (n > limit) {
      if (verbose)
        message(sprintf("WARNING clustering %d points to %d centroids: sampling %.0f points (max_points_per_centroid=%d)",
                        n, k, limit, mppc))
      keep <- rng$subset(n, limit)
    }
  }
  xt <- if (is.null(keep)) x else x[keep, , drop = FALSE]
  nt <- nrow(xt)
  if (k > nt) stop("`k` is larger than the number of training rows.", call. = FALSE)

  # Líneas 2-3 del Algoritmo 1: k puntos al azar (todas las filas si n = k).
  if (is.null(init)) init <- if (nt == k) xt else xt[rng$init(nt, k), , drop = FALSE]
  s <- emeans_begin(nt, init, nepochs, batch_size, alpha0, batch_law,
                    unused_threshold, spherical, rng, engine, threads, verbose,
                    trace_every)
  X <- if (engine == "cpp") t(xt) else xt
  r <- s$recipe
  labels_last <- rep(NA_integer_, nt)
  for (ep in seq_along(r$epoch_rows)) {
    ord <- rng$perm(ep - 1L, nt)                     # nuevo orden en cada pasada
    rows <- r$epoch_rows[ep]
    for (b in seq(1, rows, by = r$batch_size)) {
      idx <- ord[b:min(b + r$batch_size - 1, rows)]
      lab <- stream_accumulate(s, X, idx)            # líneas 6-7: asignar el lote
      if (s$last_epoch) labels_last[idx] <- lab
      emeans_update(s)                               # líneas 8-9: EMA y revival
    }
    emeans_end_epoch(s)
  }
  fit <- emeans_finalize(s)                          # línea 12: cierre
  fit$time <- proc.time()[["elapsed"]] - t0
  C <- fit$centers
  dimnames(C) <- list(seq_len(k), colnames(x))
  fit$centers <- C

  # Etiquetas: de la última pasada y, para kmeans(), asignación final (con la
  # matriz traspuesta ya preparada si se entrenó con todas las filas).
  last <- rep(NA_integer_, n)
  last[if (is.null(keep)) seq_len(n) else keep] <- labels_last
  if (final_assign) {
    Xa <- if (is.null(keep)) X else if (engine == "cpp") t(x) else x
    cluster <- assign_block(Xa, seq_len(n), C, engine, threads_arg(threads), spherical)$label
    rm(Xa)
  } else {
    cluster <- last
  }
  rm(X)
  ss <- .sum_squares(x, C, cluster, threads_arg(threads))   # withinss y totss en C++
  names(cluster) <- rownames(x); names(last) <- rownames(x)
  ok <- !is.na(cluster)
  withinss <- ss$withinss
  totss <- ss$totss
  structure(c(
    list(cluster = cluster, centers = C, totss = totss, withinss = withinss,
         tot.withinss = sum(withinss), betweenss = totss - sum(withinss),
         size = tabulate(cluster[ok], nbins = k), iter = length(r$epoch_rows),
         ifault = 0L, last_pass_cluster = last, train_rows = keep),
    fit[setdiff(names(fit), "centers")]
  ), class = c("emeans", "kmeans"))
}

## ---- metodos ----
#' @export
print.emeans <- function(x, ...) {
  r <- x$recipe
  k <- nrow(x$centers)
  if (!is.null(x$size)) {
    cat(sprintf("e-means clustering with %d clusters of sizes %s%s\n", k,
                paste(utils::head(x$size, 20), collapse = ", "),
                if (k > 20) ", ..." else ""))
  } else {
    cat(sprintf("e-means centroids: %d clusters (no labels; use predict())\n", k))
  }
  law <- if (is.na(r$batch_law)) "batch given" else paste(r$batch_law, "law")
  cat(sprintf("Passes: %s (batch %d, alpha0 = %.4g, %s%s); %d updates, %d revived clusters, %.2f s\n",
              format_passes(r$nepochs),
              r$batch_size, r$alpha0, law, if (isTRUE(x$spherical)) ", spherical" else "",
              r$total_steps, x$n_splits, x$time))
  if (!is.null(x$totss))
    cat(sprintf("Within cluster sum of squares: %g (between_SS / total_SS = %5.1f %%)\n",
                x$tot.withinss, 100 * x$betweenss / x$totss))
  cat(sprintf("Engine '%s', RNG %s. Components: %s\n", x$engine, x$rng,
              paste(names(x), collapse = ", ")))
  invisible(x)
}

#' Assign new points to the nearest e-means centroid
#'
#' Like `assign()` in the reference implementation: nearest centroid by
#' squared Euclidean distance, or by largest inner product for a spherical
#' fit.
#'
#' @param object An `"emeans"` fit.
#' @param newdata Numeric matrix or data frame with the same columns.
#' @param distance If `TRUE`, return a data frame with `cluster` and
#'   `distance`: the squared Euclidean distance or, for a spherical fit, the
#'   inner product (cosine similarity for unit rows).
#' @param engine,threads See [nearest_centroid()].
#' @param ... Unused.
#' @return Integer vector of cluster labels, or a data frame when
#'   `distance = TRUE`.
#' @export
predict.emeans <- function(object, newdata, distance = FALSE,
                           engine = c("cpp", "R"), threads = NULL, ...) {
  engine <- match.arg(engine)
  newdata <- as_data_matrix(newdata, "newdata")
  if (ncol(newdata) != ncol(object$centers))
    stop("`newdata` must have ", ncol(object$centers), " columns.", call. = FALSE)
  sph <- isTRUE(object$spherical)
  a <- assign_all(newdata, object$centers, engine, threads, ip = sph)
  if (!distance) return(a$label)
  data.frame(cluster = a$label, distance = if (sph) -a$dist / 2 else a$dist)
}
