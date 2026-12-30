## ---- lloyd ----
#' Lloyd's k-means algorithm with a per-iteration trace
#'
#' Assigns all points and recomputes the means, `iter` times, starting from
#' `centers`. An empty cluster keeps its previous centroid. Uses the same
#' engines as [emeans()], so it is a fair baseline in time and in results.
#'
#' @inheritParams emeans
#' @param centers Initial centroids (\eqn{k \times d} matrix).
#' @param iter Number of iterations (passes over the data).
#' @param keep_history Keep the centroids of every iteration.
#' @return A list with `centers`, `mse` (MSE of the centroids entering each
#'   iteration), `history` and `time` (seconds).
#' @examples
#' set.seed(1)
#' x <- matrix(rnorm(400), ncol = 2)
#' fit <- lloyd_kmeans(x, x[1:4, ], iter = 10, threads = 1)
#' fit$mse
#' @export
lloyd_kmeans <- function(x, centers, iter = 25, engine = c("cpp", "R"),
                         threads = NULL, keep_history = FALSE) {
  engine <- match.arg(engine)
  x <- as_data_matrix(x); C <- as_data_matrix(centers, "centers")
  t0 <- proc.time()[["elapsed"]]
  X <- if (engine == "cpp") t(x) else x            # mismo motor que e-means
  nth <- threads_arg(threads)
  todos <- seq_len(nrow(x))
  hist <- list(); obj <- numeric(iter)
  for (it in seq_len(iter)) {
    a <- assign_block(X, todos, C, engine, nth)   # una pasada completa
    obj[it] <- mean(a$dist)                 # MSE de los centroides de entrada
    tch <- which(a$counts > 0)              # los clusters vacíos no se mueven
    C[tch, ] <- t(a$sums[, tch, drop = FALSE]) / a$counts[tch]
    if (keep_history) hist[[it]] <- C
  }
  list(centers = C, mse = obj, history = hist,
       time = proc.time()[["elapsed"]] - t0)
}

## ---- kmeanspp ----
#' k-means++ seeding
#'
#' Chooses each initial centroid with probability proportional to its squared
#' distance to the centroids already chosen (Arthur and Vassilvitskii, 2007).
#' Uses R's current random number stream.
#'
#' @param x Numeric matrix or data frame.
#' @param k Number of centroids.
#' @return A \eqn{k \times d} matrix of initial centroids.
#' @examples
#' set.seed(1)
#' x <- matrix(rnorm(400), ncol = 2)
#' kmeanspp_init(x, 3)
#' @export
kmeanspp_init <- function(x, k) {
  x <- as_data_matrix(x)
  n <- nrow(x)
  idx <- integer(k); idx[1] <- sample.int(n, 1)
  d2 <- rowSums(sweep(x, 2, x[idx[1], ])^2)
  for (j in seq_len(k)[-1]) {
    idx[j] <- sample.int(n, 1, prob = d2)
    d2 <- pmin(d2, rowSums(sweep(x, 2, x[idx[j], ])^2))
  }
  x[idx, , drop = FALSE]
}
