## ---- aleatoriedad ----
#' Sources of randomness for e-means
#'
#' e-means draws random numbers in four places: the initial centroids, the
#' order of each pass, the choice of donors when reviving dead clusters and,
#' with `max_points_per_centroid`, the training subset.
#' `rng_r()` uses R's current random number stream (call [set.seed()] first
#' for reproducibility). `rng_numpy()` reproduces, through \pkg{reticulate},
#' exactly the numbers used by the reference Python implementation
#' (`NumpyEmeans` in Faiss) for a given seed, which allows step-by-step
#' comparisons; the algorithm itself still runs in R.
#'
#' @param seed Integer seed of the Python reference implementation.
#' @return A list of functions `init(n, k)`, `perm(epoch, n)`, `unif(k)` and
#'   `subset(n, m)` (sorted indices of `m` of `n` rows), plus a `name`.
#' @examples
#' set.seed(1)
#' rng <- rng_r()
#' rng$init(10, 3)
#' @export
rng_r <- function() {
  list(name = "R",
       init = function(n, k) sample.int(n, k),
       perm = function(epoch, n) sample.int(n),
       unif = function(k) stats::runif(k),
       subset = function(n, m) sort(sample.int(n, m)))
}

#' @rdname rng_r
#' @export
rng_numpy <- function(seed = 1234L) {
  if (!requireNamespace("reticulate", quietly = TRUE))
    stop("rng_numpy() needs the 'reticulate' package and Python with NumPy.",
         call. = FALSE)
  np <- reticulate::import("numpy", convert = FALSE)
  split_rng <- np$random$RandomState(as.integer(seed))
  epoch_seed <- function(e) (seed * 1000003 + e) %% 2^32   # _epoch_seed()
  py_perm <- function(s, n) {
    rs <- np$random$RandomState(reticulate::py_eval(sprintf("int(%.0f)", s)))
    as.integer(reticulate::py_to_r(rs$permutation(as.integer(n)))) + 1L
  }
  list(name = "NumPy",
       init = function(n, k) py_perm(seed, n)[seq_len(k)],
       perm = function(epoch, n) py_perm(epoch_seed(epoch), n),
       unif = function(k) reticulate::py_to_r(split_rng$random_sample(as.integer(k))),
       # _training_subset(): Generator.choice sin reemplazo ni barajado.
       subset = function(n, m) {
         g <- np$random$default_rng(reticulate::py_eval(sprintf("int(%.0f) %% 2**64", seed)))
         keep <- g$choice(as.integer(n), as.integer(m), replace = FALSE, shuffle = FALSE)
         sort(as.integer(reticulate::py_to_r(keep)) + 1L)
       })
}
