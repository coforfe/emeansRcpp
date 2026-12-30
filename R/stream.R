## ---- stream ----
# Ciclo de vida de e-means guiado por quien llama, como NumpyEmeans de la
# referencia: begin -> (accumulate -> update)* -> end_epoch ... -> finalize.
# emeans() usa estas mismas funciones, así que ambas vías son idénticas.
#
# El estado vive en un entorno (se modifica en el sitio):
#   C        posiciones EMA de los centroides (c_j = S_j / N_j), k x d
#   N        masas EMA N_j
#   step     actualizaciones hechas; epoch: pasada en curso (0-based)
#   pend_*   estadísticas del lote en curso (puede llegar en varios trozos)
#   pass_*   cuentas, sumas y objetivo de la pasada en curso

#' Caller-driven e-means: train on data supplied in chunks
#'
#' The same algorithm as [emeans()], driven step by step, as the `begin`,
#' `accumulate`, `update`, `end_epoch` and `finalize` methods of the
#' reference implementation (`NumpyEmeans` in 'Faiss'). Use it when the data
#' does not fit in memory or comes from a database or a file read in chunks:
#' the caller decides the order of the rows (shuffle them in every pass for
#' best results) and supplies them batch by batch.
#'
#' Every pass must supply exactly `recipe$epoch_rows[pass]` rows, grouped in
#' batches of `emeans_status(s)$expected_batch` rows (the last batch of a
#' pass may be shorter). A batch may arrive in several `emeans_accumulate()`
#' calls; all of them are assigned to the same snapshot of the centroids,
#' and `emeans_update()` then applies the batch. After the last update of a
#' pass, `emeans_end_epoch()` closes it; after the last pass,
#' `emeans_finalize()` returns the centroids. The example below shows the
#' complete loop.
#'
#' @param n Number of rows in one pass over the data.
#' @param init \eqn{k \times d} matrix of initial centroids, for example `k`
#'   rows of the data chosen at random.
#' @inheritParams emeans_recipe
#' @param spherical If `TRUE`, cluster directions: rows must have unit norm,
#'   points are assigned to the centroid with the largest inner product and
#'   the returned centroids are unit vectors (as `spherical=True` in the
#'   reference).
#' @param rng Source of random numbers for reviving clusters, see [rng_r()].
#' @param engine,threads See [emeans()].
#' @param verbose Print the plan and the objective of each pass.
#' @param trace_every Keep a copy of the centroids every `trace_every`
#'   updates (0 = none).
#' @return `emeans_begin()` returns an object of class `"emeans_stream"`
#'   (an environment that the other functions update in place).
#' @seealso [emeans()]
#' @examples
#' set.seed(1)
#' x <- rbind(matrix(rnorm(2000, 0), ncol = 2), matrix(rnorm(2000, 6), ncol = 2))
#' s <- emeans_begin(nrow(x), x[sample.int(nrow(x), 2), ], nepochs = 2, threads = 1)
#' for (pass in seq_along(s$recipe$epoch_rows)) {
#'   ord <- sample.int(nrow(x))                       # a new order in every pass
#'   done <- 0
#'   while (done < s$recipe$epoch_rows[pass]) {
#'     b <- emeans_status(s)$expected_batch
#'     emeans_accumulate(s, x[ord[done + seq_len(b)], , drop = FALSE])
#'     emeans_update(s)
#'     done <- done + b
#'   }
#'   emeans_end_epoch(s)
#' }
#' fit <- emeans_finalize(s)
#' fit$centers
#' @export
emeans_begin <- function(n, init, nepochs = 5, batch_size = NULL, alpha0 = NULL,
                         batch_law = c("auto", "throughput", "quality"),
                         unused_threshold = NULL, spherical = FALSE, rng = rng_r(),
                         engine = c("cpp", "R"), threads = NULL, verbose = FALSE,
                         trace_every = 0) {
  batch_law <- match.arg(batch_law); engine <- match.arg(engine)
  init <- as_data_matrix(init, "init")
  n <- as.numeric(n)
  if (length(n) != 1L || is.na(n) || n < 1 || n != floor(n))
    stop("`n` must be a positive whole number.", call. = FALSE)
  k <- nrow(init); d <- ncol(init)
  s <- new.env(parent = emptyenv())
  s$k <- k; s$d <- d; s$n <- n
  s$recipe <- emeans_recipe(n, k, d, nepochs, batch_size, alpha0, batch_law,
                            unused_threshold)
  s$recipe$batch_law_requested <- if (is.null(batch_size)) batch_law else NA_character_
  s$spherical <- isTRUE(spherical)
  s$engine <- engine; s$threads <- threads_arg(threads)
  s$rng <- rng; s$verbose <- isTRUE(verbose)
  s$trace_every <- as.integer(trace_every)
  # Líneas 2-3 del Algoritmo 1: centroides iniciales y masa N_j casi nula.
  s$C <- if (s$spherical) normalize_rows(init) else init
  s$N <- rep(EMEANS_INIT_USAGE, k)
  s$step <- 0L; s$epoch <- 0L; s$n_splits <- 0L
  s$iteration_stats <- list(); s$steps <- vector("list", s$recipe$total_steps)
  s$snapshots <- list(); s$finished <- FALSE; s$centers <- NULL
  stream_start_epoch(s)
  s$t0 <- proc.time()[["elapsed"]]
  if (s$verbose) stream_report_header(s)
  class(s) <- "emeans_stream"
  s
}

#' @rdname emeans_begin
#' @param s An `"emeans_stream"` object from `emeans_begin()`.
#' @param chunk Numeric matrix (or data frame) with some or all of the rows of
#'   the current batch.
#' @return `emeans_accumulate()` returns, invisibly, the labels of the rows of
#'   `chunk` (nearest centroid of the batch snapshot).
#' @export
emeans_accumulate <- function(s, chunk) {
  stream_check(s)
  chunk <- as_data_matrix(chunk, "chunk")
  if (ncol(chunk) != s$d) stop("`chunk` must have ", s$d, " columns.", call. = FALSE)
  if (s$spherical) check_unit_rows(chunk, "chunk")
  X <- if (s$engine == "cpp") t(chunk) else chunk
  invisible(stream_accumulate(s, X, seq_len(nrow(chunk))))
}

#' @rdname emeans_begin
#' @return `emeans_update()` and `emeans_end_epoch()` return `s` invisibly.
#' @export
emeans_update <- function(s) {
  stream_check(s)
  expected <- stream_expected(s)
  if (s$pend_n != expected)
    stop(sprintf("the current batch needs %d rows and %d were accumulated.",
                 expected, s$pend_n), call. = FALSE)
  r <- s$recipe
  alpha <- emeans_alpha(r$alpha0, s$step, r$total_steps)
  cnt <- s$pend_counts
  s$pass_obj <- s$pass_obj + s$pend_obj
  s$pass_counts <- s$pass_counts + cnt
  if (s$last_epoch) s$pass_sums <- s$pass_sums + s$pend_sums
  tch <- which(cnt > 0)
  # Línea 8 (Ec. 2): EMA de N_j y S_j escrita sobre c_j = S_j / N_j:
  #   c_j <- c_j + w_j (media del lote - c_j),  w_j = alpha n_j / N_j(nuevo)
  if (alpha == 1) {
    retained <- 0
  } else {
    s$N <- s$N * (1 - alpha)
    retained <- s$N[tch]
  }
  mass <- retained + alpha * cnt[tch]
  mu   <- t(s$pend_sums[, tch, drop = FALSE]) / cnt[tch]   # media del lote
  w    <- alpha * cnt[tch] / mass                           # cuánto se mueve c_j
  Cn   <- s$C[tch, , drop = FALSE]
  Cn   <- Cn + w * (mu - Cn)
  Cn[w == 1, ] <- mu[w == 1, , drop = FALSE]
  s$C[tch, ] <- Cn
  s$N[tch]   <- mass
  # Línea 9: revival cada 5 actualizaciones.
  ns <- 0L
  if ((s$step + 1L) %% EMEANS_CHECK_EVERY == 0L && r$tau > 0) {
    rv <- revive_dead(s$C, s$N, r$tau, s$rng$unif)
    s$C <- rv$C; s$N <- rv$N; ns <- rv$nsplit; s$n_splits <- s$n_splits + ns
  }
  s$step <- s$step + 1L
  s$steps[[s$step]] <- c(step = s$step, epoch = s$epoch + 1L, alpha = alpha,
                         batch_mse = s$pend_obj / expected, nsplit = ns)
  s$epoch_done <- s$epoch_done + expected
  s$pend_n <- 0L
  if (s$trace_every > 0 && (s$step %% s$trace_every == 0L || s$step == 1L))
    s$snapshots[[length(s$snapshots) + 1L]] <- list(step = s$step, centers = stream_readout(s))
  invisible(s)
}

#' @rdname emeans_begin
#' @export
emeans_end_epoch <- function(s) {
  stream_check(s)
  rows <- s$recipe$epoch_rows[s$epoch + 1L]
  if (s$pend_n > 0 || s$epoch_done != rows)
    stop(sprintf("pass %d needs %d rows and %d were applied.", s$epoch + 1L, rows,
                 s$epoch_done), call. = FALSE)
  stat <- c(epoch = s$epoch + 1L, rows = rows, obj = s$pass_obj,
            mse = s$pass_obj / rows, time = proc.time()[["elapsed"]] - s$t0,
            imbalance_factor = s$k * sum(s$pass_counts^2) / rows^2,
            nsplit = s$n_splits - s$splits_before)
  s$iteration_stats[[length(s$iteration_stats) + 1L]] <- stat
  s$epoch <- s$epoch + 1L
  if (s$verbose) stream_report_epoch(s, stat)
  if (s$epoch < length(s$recipe$epoch_rows)) stream_start_epoch(s)
  invisible(s)
}

#' @rdname emeans_begin
#' @return `emeans_finalize()` returns an object of class `"emeans"` with
#'   `centers` (closing means of the last pass), `obj`, `iteration_stats`,
#'   `recipe`, `n_splits`, `steps`, `snapshots`, `time`, `engine`, `rng` and
#'   `spherical`. It has no cluster labels; use [predict.emeans()] for them.
#' @export
emeans_finalize <- function(s) {
  if (!inherits(s, "emeans_stream")) stop("`s` must come from emeans_begin().", call. = FALSE)
  if (s$finished) return(stream_result(s))
  if (s$epoch != length(s$recipe$epoch_rows))
    stop(sprintf("training is not finished: %d of %d passes done.", s$epoch,
                 length(s$recipe$epoch_rows)), call. = FALSE)
  # Línea 12: cierre con la media de los puntos asignados en la última pasada;
  # los centroides sin puntos conservan su posición.
  nonempty <- s$pass_counts > 0
  C <- s$C
  C[nonempty, ] <- t(s$pass_sums[, nonempty, drop = FALSE]) / s$pass_counts[nonempty]
  if (s$spherical) C <- normalize_rows(C)
  s$centers <- C
  s$time <- proc.time()[["elapsed"]] - s$t0
  s$finished <- TRUE
  stream_result(s)
}

#' @rdname emeans_begin
#' @return `emeans_status()` returns a list with `step` (updates done),
#'   `total_steps`, `epoch` (passes done), `n_epochs`, `expected_batch` (rows
#'   the next update needs), `pending_rows` (rows already accumulated for it),
#'   `n_splits` and `obj` (objective of each finished pass).
#' @export
emeans_status <- function(s) {
  if (!inherits(s, "emeans_stream")) stop("`s` must come from emeans_begin().", call. = FALSE)
  running <- !s$finished && s$epoch < length(s$recipe$epoch_rows)
  list(step = s$step, total_steps = s$recipe$total_steps, epoch = s$epoch,
       n_epochs = length(s$recipe$epoch_rows),
       expected_batch = if (running) stream_expected(s) else 0L,
       pending_rows = s$pend_n, n_splits = s$n_splits,
       obj = vapply(s$iteration_stats, function(z) z[["obj"]], numeric(1)))
}

#' @rdname emeans_begin
#' @return `emeans_current_centroids()` returns the current centroids (unit
#'   directions when `spherical = TRUE`), as `current_centroids()` in the
#'   reference.
#' @export
emeans_current_centroids <- function(s) {
  if (!inherits(s, "emeans_stream")) stop("`s` must come from emeans_begin().", call. = FALSE)
  if (s$finished) s$centers else stream_readout(s)
}

#' @export
print.emeans_stream <- function(x, ...) {
  st <- emeans_status(x)
  cat(sprintf("e-means stream: k = %d, d = %d, n = %.0f; pass %d of %d, update %d of %d%s\n",
              x$k, x$d, x$n, min(st$epoch + 1L, st$n_epochs), st$n_epochs, st$step,
              st$total_steps, if (x$finished) " (finished)" else ""))
  if (!x$finished && st$expected_batch > 0)
    cat(sprintf("  next update: %d rows (%d accumulated)\n", st$expected_batch, st$pending_rows))
  invisible(x)
}

# --- Funciones internas --------------------------------------------------------

stream_check <- function(s) {
  if (!inherits(s, "emeans_stream")) stop("`s` must come from emeans_begin().", call. = FALSE)
  if (s$finished || s$epoch >= length(s$recipe$epoch_rows))
    stop("all passes are done; call emeans_finalize().", call. = FALSE)
}

# Filas que necesita la siguiente actualización (el último lote de la pasada
# puede ser más corto).
stream_expected <- function(s) {
  as.integer(min(s$recipe$batch_size, s$recipe$epoch_rows[s$epoch + 1L] - s$epoch_done))
}

stream_start_epoch <- function(s) {
  s$epoch_done <- 0; s$splits_before <- s$n_splits
  s$pass_counts <- numeric(s$k); s$pass_obj <- 0
  s$last_epoch <- s$epoch == length(s$recipe$epoch_rows) - 1L
  s$pass_sums <- if (s$last_epoch) matrix(0, s$d, s$k) else NULL
  s$pend_n <- 0L
}

# Centroides con los que se asigna: las posiciones EMA, o sus direcciones
# unitarias en modo esférico.
stream_readout <- function(s) if (s$spherical) normalize_rows(s$C) else s$C

# Asigna las filas idx de X (d x n con el motor "cpp"; n x d con "R") a la
# instantánea del lote y acumula cuentas, sumas (d x k) y objetivo.
stream_accumulate <- function(s, X, idx) {
  m <- length(idx)
  expected <- stream_expected(s)
  if (s$pend_n + m > expected)
    stop(sprintf("the current batch needs %d rows; %d would exceed it.", expected,
                 s$pend_n + m), call. = FALSE)
  first <- s$pend_n == 0L
  if (first) s$batch_C <- stream_readout(s)
  a <- assign_block(X, idx, s$batch_C, s$engine, s$threads, s$spherical)
  obj <- sum(a$dist) + if (s$spherical) 2 * m else 0
  if (first) {
    s$pend_counts <- a$counts; s$pend_sums <- a$sums; s$pend_obj <- obj
  } else {
    s$pend_counts <- s$pend_counts + a$counts
    s$pend_sums <- s$pend_sums + a$sums
    s$pend_obj <- s$pend_obj + obj
  }
  s$pend_n <- s$pend_n + m
  a$label
}

stream_result <- function(s) {
  C <- s$centers
  structure(list(
    centers = C, obj = vapply(s$iteration_stats, function(z) z[["obj"]], numeric(1)),
    iteration_stats = stats_frame(s$iteration_stats), recipe = s$recipe,
    n_splits = s$n_splits, steps = stats_frame(s$steps), snapshots = s$snapshots,
    time = s$time, engine = s$engine, rng = s$rng$name, spherical = s$spherical
  ), class = "emeans")
}

stats_frame <- function(rows) {
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(data.frame())
  as.data.frame(do.call(rbind, rows))
}

stream_report_header <- function(s) {
  r <- s$recipe
  law <- if (is.na(r$batch_law)) "batch given" else if (identical(r$batch_law_requested, "auto"))
    sprintf("%s batch law, auto for %s", r$batch_law, r$batch_law_reason) else
      sprintf("%s batch law", r$batch_law)
  if (s$spherical) law <- paste0(law, ", spherical")
  message("This is e-means. If you use it, please cite the e-means paper ",
          "(Bessa et al., 2026, arXiv:2611.09501).")
  message(sprintf("Clustering %.0f points in %dD to %d clusters, %s epochs (batch %d, alpha0 %.3g, %s)",
                  s$n, s$d, s$k, format_passes(sum(r$epoch_rows) / s$n), r$batch_size,
                  r$alpha0, law))
}

stream_report_epoch <- function(s, stat) {
  r <- s$recipe; e <- s$epoch
  rows <- r$epoch_rows[e]
  partial <- if (rows == s$n) "" else sprintf(" (%.0f of %.0f rows)", rows, s$n)
  message(sprintf("  Epoch %s / %s%s, iteration %d / %d (%.2f s): objective=%g",
                  format_passes(sum(r$epoch_rows[seq_len(e)]) / s$n),
                  format_passes(sum(r$epoch_rows) / s$n), partial,
                  sum(r$epoch_steps[seq_len(e)]), r$total_steps, stat[["time"]],
                  stat[["obj"]]))
}

format_passes <- function(p) sprintf("%.4g", p)

# Proyección de filas a norma 1 como normalize_into() de la referencia:
# primero se divide por el máximo absoluto (evita desbordes); el cero sigue
# siendo cero.
normalize_rows <- function(m) {
  mx <- apply(abs(m), 1, max)
  w <- m / ifelse(mx > 0, mx, 1)
  nr <- sqrt(rowSums(w^2))
  w / ifelse(nr > 0, nr, 1)
}

check_unit_rows <- function(x, arg = "x", tol = 1e-4) {
  nr <- sqrt(rowSums(x^2))
  if (any(nr > 0 & abs(nr - 1) > tol))          # las filas nulas se admiten
    stop("with `spherical = TRUE` the rows of `", arg, "` must have unit norm; ",
         "divide each row by its norm first.", call. = FALSE)
  invisible(TRUE)
}
