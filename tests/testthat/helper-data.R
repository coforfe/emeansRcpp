# Tres grupos gaussianos bien separados en 4 dimensiones.
blobs <- function(n = 600, seed = 1) {
  set.seed(seed)
  centers <- rbind(c(0, 0, 0, 0), c(8, 8, 0, 0), c(0, 8, 8, 8))
  lab <- sample.int(3, n, replace = TRUE)
  list(x = centers[lab, ] + matrix(rnorm(n * 4), ncol = 4), lab = lab,
       centers = centers)
}
