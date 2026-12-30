#' emeansRcpp: fast mini-batch k-means with exponential moving averages
#'
#' R implementation of e-means (Bessa et al., 2026). The main entry point is
#' [emeans()]. [lloyd_kmeans()] and [kmeanspp_init()] provide the classical
#' baselines, and [nearest_centroid()] / [cluster_mse()] evaluate any set of
#' centroids.
#'
#' Two engines are available. `engine = "R"` is written in base R and is
#' meant for reading and teaching. `engine = "cpp"` (the default) performs the
#' nearest-centroid search in C++ with blocked BLAS products and OpenMP; the
#' algorithm itself is the same R code in both cases.
#'
#' @section Relation to other implementations:
#' The package ports `NumpyEmeans`, the reference implementation of the authors
#' in 'Faiss' (`faiss/contrib/e_means`), without modifying the algorithm. With
#' the same random numbers ([rng_numpy()]) both give the same results up to
#' rounding, in all the options; the vignette shows the comparison.
#'
#' The CRAN package 'emeans' implements the basic algorithm. As of its version
#' 0.1.0, these are the differences in the algorithm:
#' * Batch size: here the default law depends on the dimension of the data, and
#'   batches are about 8 times smaller when \eqn{d \le 16} (`batch_law`);
#'   'emeans' uses the smaller batches above 2 million rows.
#' * Rows per pass: here the last, incomplete batch of each pass is used, as in
#'   the reference; 'emeans' leaves those rows out of the pass.
#' * Passes: here `nepochs` may be fractional.
#' * Revival of clusters: here it is off by default when \eqn{d \le 2}, as in the
#'   reference.
#' * Only here: spherical clustering, training on a random subset
#'   (`max_points_per_centroid`) and training on data supplied in chunks
#'   ([emeans_begin()]).
#' * Only in 'emeans': several random starts in one call (`nstart`).
#'
#' @references Bessa, S., Mazare, P.-E., Szilvasy, G., Touvron, H., Picard, D.,
#'   Douze, M. and Jegou, H. (2026). e-means: outperforming k-means (in
#'   one-tenth the epochs). arXiv:2611.09501.
#'   \doi{10.48550/arXiv.2611.09501}
#'
#'   Douze, M. et al. (2024). The Faiss library. arXiv:2401.08281.
#'   \doi{10.48550/arXiv.2401.08281}
#'
#'   Lloyd, S. (1982). Least squares quantization in PCM. IEEE Transactions on
#'   Information Theory, 28(2), 129-137. \doi{10.1109/TIT.1982.1056489}
#' @keywords internal
#' @useDynLib emeansRcpp, .registration = TRUE
#' @importFrom Rcpp evalCpp
"_PACKAGE"
