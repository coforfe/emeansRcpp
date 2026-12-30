## ---- revival ----
# Revival de clusters muertos (Sec. 3.1 y Ec. 8 del artículo).
# Clusters con masa N_j < tau * media(N) se recolocan partiendo donantes
# elegidos sin reemplazo con probabilidad proporcional a N_j (truco de Gumbel).
revive_dead <- function(C, N, tau, unif) {
  k <- nrow(C); d <- ncol(C)
  threshold <- sum(N) * tau / k
  unused <- N < threshold
  donors <- (!unused) & (N > 0)
  nsplit <- min(sum(unused), sum(donors))
  if (nsplit == 0) return(list(C = C, N = N, nsplit = 0L))
  u <- pmax(unif(k), .Machine$double.xmin)
  keys <- rep(-Inf, k)
  keys[donors] <- log(N[donors]) - log(-log(u[donors]))
  source <- order(keys, decreasing = TRUE)[seq_len(nsplit)]
  target <- which(unused)[seq_len(nsplit)]
  # Donante y revivido se separan con signos alternos por coordenada (1 -/+ delta).
  off <- EMEANS_SPLIT_EPSILON * rep(c(1, -1), length.out = d)
  base <- C[source, , drop = FALSE]
  donor <- sweep(base, 2, 1 - off, `*`)
  child <- sweep(base, 2, 1 + off, `*`)
  same <- rowSums(donor != child) == 0           # p. ej., centroide en el origen
  if (any(same)) child[same, 1] <- child[same, 1] + .Machine$double.xmin
  half <- N[source] / 2
  C[source, ] <- donor; N[source] <- half
  C[target, ] <- child; N[target] <- half
  list(C = C, N = N, nsplit = nsplit)
}
