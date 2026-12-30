# emeansRcpp 1.0.2

* Native routines can only be called through their registered symbols
  (`R_forceSymbols()`), as the checks of R-devel now recommend. No change in
  results.
* The package has a logo, a README and a public repository:
  <https://github.com/coforfe/emeansRcpp> (`URL` and `BugReports` fields).

# emeansRcpp 1.0.1

* The Description field and the package help page explain the algorithm, its
  relation to the reference implementation and the differences from other
  implementations of e-means.
* Links, code and lists in the help pages are now formatted (they appeared as
  raw markdown).
* The code has not changed.

# emeansRcpp 1.0.0

* First version. The package was first submitted to CRAN as 'emeansR' on
  2026-11-11; it was renamed because another, unrelated package with that name
  was submitted the same day.
* `emeans()`: e-means clustering (exponential moving averages of cluster masses
  and sums, cosine step schedule, revival of dead clusters, last-pass means and
  scaling laws for batch size and initial step), with a base R engine and a
  'C++' engine (blocked 'BLAS' products and 'OpenMP').
* `lloyd_kmeans()` and `kmeanspp_init()` as baselines; `nearest_centroid()`,
  `cluster_mse()` and `predict()` to evaluate centroids.
* Results are also `kmeans` objects: `cluster`, `centers`, `totss`,
  `withinss`, `tot.withinss`, `betweenss`, `size`, `iter` and `ifault` as in
  `stats::kmeans()`, so `fitted()` and code written for `kmeans()` work
  unchanged. `k` may be a matrix of initial centroids, like `centers` in
  `kmeans()`. With `final_assign = TRUE` (default) every row is assigned to
  the returned centroids; the labels of the last pass stay in
  `last_pass_cluster`.
* Every option of the reference implementation (`NumpyEmeans` in 'Faiss'):
  fractional passes (`nepochs = 1.5`), `spherical = TRUE`,
  `max_points_per_centroid`, `verbose`, the moving-pass objective `obj` and
  `iteration_stats` (with `imbalance_factor`), and its caller-driven interface
  for data supplied in chunks: `emeans_begin()`, `emeans_accumulate()`,
  `emeans_update()`, `emeans_end_epoch()`, `emeans_finalize()`,
  `emeans_status()` and `emeans_current_centroids()`.
* `predict()` can return distances (or cosine similarities for spherical
  fits).
* `rng_numpy()` reproduces the random numbers of the Python reference
  implementation for step-by-step validation; with it, all the options above
  give the same results as the reference (see the vignette).
* A single vignette with two tabs ("Part 1 · How to use emeansRcpp" and
  "Part 2 · Comparison with the Python reference"); its comparison part reads
  results stored in `inst/extdata` and does not run Python.
