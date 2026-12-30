## ---- constantes ----
# Constantes de la receta oficial (base.py de faiss.contrib.e_means).
EMEANS_ALPHA_MIN_FACTOR <- 0.1     # epsilon de la Ec. 5: suelo del coseno
EMEANS_CHECK_EVERY      <- 5L      # revisar clusters muertos cada 5 lotes
EMEANS_INIT_USAGE       <- 2^-16   # masa inicial N_j (el artículo usa 1e-10)
EMEANS_SPLIT_EPSILON    <- 1e-4    # perturbación delta al partir un donante
EMEANS_TAU              <- 0.1     # umbral de revival: N_j < tau * media(N)
EMEANS_NO_REVIVAL_MAX_D <- 2       # d <= 2: revival desactivado por defecto
EMEANS_AUTO_QUALITY_MAX_D <- 16    # d <= 16: ley de lote "quality"

# Leyes de escala (coeficientes publicados con el código de faiss).
EMEANS_BATCH_LAWS <- list(
  throughput = c(C = 0.035134,   k = 0.134749, n = 0.876473, T = 0.813344),
  quality    = c(C = 0.00439175, k = 0.134749, n = 0.876473, T = 0.813344)
)
EMEANS_ALPHA_LAW <- c(C = 0.8244, k = -0.4617, B = 0.9003, n = -0.4498, T = -0.1057)

# Redondeo a la potencia de 2 más cercana (empates hacia arriba, como en Python).
round_pow2 <- function(value) {
  if (value <= 1) return(1)
  low  <- 2^floor(log2(value))
  high <- 2 * low
  if (value / low < high / value) low else high
}

## ---- receta ----
#' Batch size, initial step and revival threshold chosen by e-means
#'
#' Applies the empirical scaling laws of e-means: the batch size \eqn{B}
#' grows almost linearly with \eqn{n}, and the initial step \eqn{\alpha_0}
#' is coupled to \eqn{B}, \eqn{k}, \eqn{n} and the number of passes. It also
#' plans the rows of each pass: a fractional budget such as `nepochs = 1.5`
#' gives whole passes, then a partial pass over the first rows of a fresh
#' random order, then a final whole pass whose assignments give the closing
#' means (as `_epoch_rows()` in the reference implementation). Below one pass
#' (e.g. `nepochs = 0.5`) there is a single partial pass.
#'
#' @param n Number of training points.
#' @param k Number of clusters.
#' @param d Dimension of the points.
#' @param nepochs Number of passes over the data (\eqn{T}); fractions such as
#'   `1.5` are allowed.
#' @param batch_size Optional batch size; overrides the batch law.
#' @param alpha0 Optional initial step; overrides the step law.
#' @param batch_law `"auto"` (quality law when `d <= 16`, throughput law
#'   otherwise), `"throughput"` or `"quality"` (batches about 8 times smaller).
#' @param unused_threshold Revival threshold \eqn{\tau}. `NULL` means 0.1, or
#'   0 (no revival) when `d <= 2`.
#' @return A list with `batch_law`, `batch_law_reason`, `batch_size`,
#'   `alpha0`, `tau`, `nepochs`, `steps_per_pass`, `epoch_rows` (rows of each
#'   pass), `epoch_steps` (updates of each pass) and `total_steps`.
#' @examples
#' emeans_recipe(n = 1e5, k = 256, d = 64, nepochs = 3)
#' emeans_recipe(n = 1e5, k = 256, d = 64, nepochs = 1.5)$epoch_rows
#' @export
emeans_recipe <- function(n, k, d, nepochs = 5, batch_size = NULL,
                          alpha0 = NULL, batch_law = c("auto", "throughput", "quality"),
                          unused_threshold = NULL) {
  batch_law <- match.arg(batch_law)
  n <- as.numeric(n); k <- as.numeric(k)
  nepochs <- check_nepochs(nepochs)
  # 1) Ley de lote: "quality" en baja dimensión, "throughput" en alta.
  if (batch_law == "auto") {
    law <- if (d <= EMEANS_AUTO_QUALITY_MAX_D) "quality" else "throughput"
    reason <- sprintf("d %s %d", if (d <= EMEANS_AUTO_QUALITY_MAX_D) "<=" else ">",
                      EMEANS_AUTO_QUALITY_MAX_D)
  } else {
    law <- batch_law; reason <- "requested"
  }
  if (is.null(batch_size)) {
    p   <- EMEANS_BATCH_LAWS[[law]]
    raw <- p[["C"]] * k^p[["k"]] * n^p[["n"]] * nepochs^p[["T"]]
    B   <- round_pow2(raw)
    B   <- if (law == "throughput") min(B, round_pow2(n / 2)) else min(B, n %/% 2)
    B   <- max(1, min(B, n))
  } else {
    B <- min(as.integer(batch_size), n)
    if (is.na(B) || B < 1) stop("`batch_size` must be a positive integer.", call. = FALSE)
    law <- NA_character_; reason <- "batch_size given"
  }
  # 2) Ley del paso inicial, acoplada al lote y recortada a [1e-4, 1].
  if (is.null(alpha0)) {
    a <- EMEANS_ALPHA_LAW
    alpha0 <- a[["C"]] * k^a[["k"]] * B^a[["B"]] * n^a[["n"]] * nepochs^a[["T"]]
    alpha0 <- min(max(alpha0, 1e-4), 1)
  } else {
    alpha0 <- as.numeric(alpha0)
    if (length(alpha0) != 1L || is.na(alpha0) || alpha0 <= 0 || alpha0 > 1)
      stop("`alpha0` must be in (0, 1].", call. = FALSE)
  }
  # 3) Umbral de revival por defecto según la dimensión.
  tau <- if (is.null(unused_threshold)) {
    if (d <= EMEANS_NO_REVIVAL_MAX_D) 0 else EMEANS_TAU
  } else {
    tau <- as.numeric(unused_threshold)
    if (length(tau) != 1L || is.na(tau) || tau < 0)
      stop("`unused_threshold` must be >= 0 (0 disables revival).", call. = FALSE)
    tau
  }
  # 4) Filas de cada pasada y número de actualizaciones (el último lote
  #    incompleto de cada pasada se conserva).
  rows  <- epoch_rows(n, nepochs)
  steps <- ceiling(rows / B)
  list(batch_law = law, batch_law_reason = reason, batch_size = as.integer(B),
       alpha0 = alpha0, tau = tau, nepochs = nepochs,
       steps_per_pass = ceiling(n / B), epoch_rows = rows, epoch_steps = steps,
       total_steps = sum(steps))
}

# Pasadas enteras, un prefijo fraccionario y la pasada final completa
# (_epoch_rows() de la referencia). round() de R redondea los empates al par,
# igual que Python.
epoch_rows <- function(n, nepochs) {
  whole <- floor(nepochs)
  remainder <- round((nepochs - whole) * n)
  if (whole == 0) {
    if (remainder < 1)
      stop("`nepochs` is too small: it covers no rows of the data.", call. = FALSE)
    return(remainder)
  }
  c(rep(n, whole - 1), if (remainder > 0) remainder, n)
}

check_nepochs <- function(nepochs) {
  nepochs <- suppressWarnings(as.numeric(nepochs))
  if (length(nepochs) != 1L || is.na(nepochs) || !is.finite(nepochs) || nepochs <= 0)
    stop("`nepochs` must be a positive number (fractions such as 1.5 are allowed).",
         call. = FALSE)
  nepochs
}

## ---- calendario ----
#' Cosine step schedule of e-means
#'
#' \deqn{\alpha(t) = \alpha_0 \left(\varepsilon + (1-\varepsilon)
#'   \tfrac{1}{2}\left(1 + \cos(\pi t / M)\right)\right),\quad \varepsilon = 0.1.}
#'
#' @param alpha0 Initial step.
#' @param step Update index \eqn{t}, starting at 0.
#' @param total_steps Total number of updates \eqn{M}.
#' @return The step \eqn{\alpha(t)}.
#' @examples
#' emeans_alpha(0.5, step = 0:4, total_steps = 4)
#' @export
emeans_alpha <- function(alpha0, step, total_steps) {
  frac <- pmin(step, total_steps) / max(1, total_steps)
  alpha0 * (EMEANS_ALPHA_MIN_FACTOR +
              (1 - EMEANS_ALPHA_MIN_FACTOR) * 0.5 * (1 + cos(pi * frac)))
}
