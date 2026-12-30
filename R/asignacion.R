# Validación de los datos de entrada (matriz numérica finita).
as_data_matrix <- function(x, arg = "x") {
  if (is.data.frame(x)) x <- as.matrix(x)
  if (!is.matrix(x)) x <- as.matrix(x)
  if (!is.numeric(x)) stop("`", arg, "` must be numeric.", call. = FALSE)
  if (nrow(x) < 1L || ncol(x) < 1L) stop("`", arg, "` must not be empty.", call. = FALSE)
  if (anyNA(x) || any(!is.finite(x)))
    stop("`", arg, "` must not contain missing or infinite values.", call. = FALSE)
  storage.mode(x) <- "double"
  x
}

## ---- asignacion ----
#' Nearest centroid of each point
#'
#' Exact squared Euclidean search, using
#' \eqn{\lVert x - c\rVert^2 = \lVert x\rVert^2 - 2 x^\top c + \lVert c\rVert^2}.
#'
#' @param x Numeric matrix or data frame (\eqn{n \times d}).
#' @param centers Numeric matrix of centroids (\eqn{k \times d}).
#' @param engine `"cpp"` (blocked BLAS + OpenMP) or `"R"` (base R; builds the
#'   full \eqn{n \times k} matrix).
#' @param threads Number of OpenMP threads for `engine = "cpp"`; `NULL` uses
#'   `getOption("emeansRcpp.threads")` or, if unset, the OpenMP default.
#' @return A list with `cluster` (integer labels, 1-based) and `dist`
#'   (squared distances).
#' @examples
#' x <- matrix(c(0, 0.1, 5, 5.2), ncol = 1)
#' nearest_centroid(x, matrix(c(0, 5), ncol = 1), threads = 1)
#' @export
nearest_centroid <- function(x, centers, engine = c("cpp", "R"), threads = NULL) {
  engine <- match.arg(engine)
  x <- as_data_matrix(x)
  centers <- as_data_matrix(centers, "centers")
  if (ncol(centers) != ncol(x)) stop("`centers` must have ncol(x) columns.", call. = FALSE)
  a <- assign_all(x, centers, engine, threads)
  list(cluster = a$label, dist = a$dist)
}

#' Mean squared error of a set of centroids
#'
#' \eqn{\mathrm{MSE}(X, C) = \frac{1}{n}\sum_i \min_j \lVert x_i - c_j\rVert^2},
#' i.e. the k-means objective (total within-cluster sum of squares) divided by
#' \eqn{n}.
#'
#' @inheritParams nearest_centroid
#' @return A number.
#' @examples
#' set.seed(1)
#' x <- matrix(rnorm(200), ncol = 2)
#' cluster_mse(x, x[1:3, ], threads = 1)
#' @export
cluster_mse <- function(x, centers, engine = c("cpp", "R"), threads = NULL) {
  mean(nearest_centroid(x, centers, match.arg(engine), threads)$dist)
}

threads_arg <- function(threads) {
  if (is.null(threads)) threads <- getOption("emeansRcpp.threads", 0L)
  as.integer(threads)
}

## ---- motores ----
# Dos motores de asignación con la misma interfaz. Para las filas idx de un
# lote devuelven etiquetas, distancias, cuentas n_j y sumas s_j (d x k). El
# algoritmo no cambia: solo cambia quién busca el centroide más cercano.
#   * "R":   R base (didáctico): tcrossprod + max.col + rowsum. X es n x d.
#   * "cpp": núcleo C++ (src/emeans_kernel.cpp): BLAS por bloques + OpenMP.
#            X es d x n (cada punto, una columna contigua).
# Con ip = TRUE (modo esférico) gana el mayor producto escalar y dist es
# -2 * producto, como en la referencia.
assign_block <- function(X, idx, centers, engine, threads, ip = FALSE) {
  k <- nrow(centers)
  if (engine == "cpp") {
    r <- .assign_accumulate(X, idx, t(centers), threads, 0L, as.integer(ip))
    return(list(label = r$label, dist = r$dist, counts = as.numeric(r$counts),
                sums = r$sums))
  }
  xb <- X[idx, , drop = FALSE]
  cross <- tcrossprod(xb, centers)                         # m x k
  score <- if (ip) -2 * cross else sweep(-2 * cross, 2, rowSums(centers^2), `+`)
  lab <- max.col(-score, ties.method = "first")
  best <- score[cbind(seq_along(lab), lab)]
  dist <- if (ip) best else pmax(rowSums(xb^2) + best, 0)
  sums <- matrix(0, ncol(xb), k)
  rs <- rowsum(xb, lab, reorder = TRUE)
  sums[, as.integer(rownames(rs))] <- t(rs)
  list(label = lab, dist = dist, counts = tabulate(lab, nbins = k), sums = sums)
}

# Asignación de una matriz completa (n x d) con el motor elegido.
assign_all <- function(x, centers, engine = "cpp", threads = NULL, ip = FALSE) {
  X <- if (engine == "cpp") t(x) else x
  assign_block(X, seq_len(nrow(x)), centers, engine, threads_arg(threads), ip)
}
