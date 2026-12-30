<!-- README.md is generated from README.Rmd: edit this file and, with the package installed, run
     Rscript -e 'knitr::knit("README.Rmd")' -->



# emeansRcpp <img src="man/figures/logo.png" align="right" height="190" alt="emeansRcpp logo" />

<!-- badges: start -->
[![R-CMD-check](https://github.com/coforfe/emeansRcpp/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/coforfe/emeansRcpp/actions/workflows/R-CMD-check.yaml)
[![License: MIT](https://img.shields.io/badge/license-MIT-1d6f9a.svg)](https://github.com/coforfe/emeansRcpp/blob/main/LICENSE.md)
<!-- badges: end -->

**k-means for large data, in a few passes.** emeansRcpp brings to R
*e-means*, the mini-batch k-means published by Meta FAIR in 2026
([Bessa et al.](https://doi.org/10.48550/arXiv.2611.09501)). It is an R port, with a C++ engine, of
the reference implementation in [Faiss](https://github.com/facebookresearch/faiss).

- **Fast.** Centroids move after every batch, not once per pass, so large problems need few passes.
- **Familiar.** The result is a `kmeans` object: code written for `kmeans()` keeps working.
- **Complete.** Fractional passes, cosine similarity, random subsets and data larger than memory.
- **Checked.** With the same random numbers it gives the same results as the Python reference.

<br clear="right" />





<p align="center">
<img src="man/figures/README-hero-1.png" width="100%" alt="Left: paths of six centroids; k-means takes a few long jumps and e-means many short steps, and both end in the same place. Right: error against passes; e-means goes below the 25-pass error of k-means in a few passes" />
</p>


[Install](#install) · [Quick tour](#quick-tour) · [Choose a function](#which-function-do-i-need) ·
[Same results as Python](#same-results-as-the-python-reference) · [Limits](#good-to-know) ·
[The guide](#the-guide) · [Resumen en español](https://github.com/coforfe/emeansRcpp/blob/main/pkgdown/es/README.md)

## Install

```r
# From CRAN, once the package is available there
install.packages("emeansRcpp")

# From GitHub
# install.packages("remotes")
remotes::install_github("coforfe/emeansRcpp", build_vignettes = TRUE)
```

The package contains C++ code, so you need a compiler:
[Rtools](https://cran.r-project.org/bin/windows/Rtools/) on Windows or the Xcode command line
tools on macOS. Building the guide also needs the suggested packages; drop
`build_vignettes = TRUE` for a lighter installation.

## Quick tour

### 1. Find groups

Give the data, the number of groups and the number of passes. The batch size and the step are
chosen for you. Here, 3,000 points around six centers:


``` r
library(emeansRcpp)

set.seed(1)
centers <- rbind(c(-6, -4), c(-5, 5), c(0, 0), c(5, 6), c(6, -5), c(1, -8))
x <- centers[sample.int(6, 3000, replace = TRUE), ] + matrix(rnorm(6000, sd = 1.2), ncol = 2)

set.seed(11)
fit <- emeans(x, k = 6, nepochs = 3)
fit$size
#> [1] 498 463 513 539 494 493
round(fit$centers, 2)
#>    [,1]  [,2]
#> 1  4.98  5.98
#> 2  0.09 -0.03
#> 3 -5.06  5.05
#> 4  6.00 -4.95
#> 5 -5.97 -4.00
#> 6  1.09 -7.93
```

These are the points of the figure at the top of the page.

### 2. Use it like kmeans()

The fit has the components of `kmeans()`, and `predict()` assigns new rows:


``` r
class(fit)
#> [1] "emeans" "kmeans"
fit$betweenss / fit$totss                                 # variance explained by the groups
#> [1] 0.9448864
predict(fit, rbind(c(5, 5), c(0, -8)), distance = TRUE)   # squared distance
#>   cluster  distance
#> 1       1 0.9601762
#> 2       6 1.1920805
```

### 3. Large problems: fewer passes

Search systems summarize many vectors with hundreds of centroids. Take 20,000 vectors of
dimension 32 (`train`) and 128 groups. From the same start, k-means reaches an error of
15.4184 after 25 passes; e-means reaches
15.1338 after two and 14.8606 after three.

```r
fit <- emeans(train, k = 128, nepochs = 3)
```

### 4. Data that do not fit in memory

You supply the rows; the algorithm asks for the size of the next batch. Here the rows come from a
matrix, but they could come from a file or a database:


``` r
s <- emeans_begin(n = nrow(x), init = x[1:6, ], nepochs = 2)
for (rows in s$recipe$epoch_rows) {                # one turn per pass
  done <- 0
  while (done < rows) {
    b <- emeans_status(s)$expected_batch           # rows of the next batch
    emeans_accumulate(s, x[done + seq_len(b), ])
    emeans_update(s)
    done <- done + b
  }
  emeans_end_epoch(s)
}
streamed <- emeans_finalize(s)
dim(streamed$centers)
#> [1] 6 2
```

### 5. Data with outliers

A few very distant points can be absorbed by a large group. A k-means++ start, without revival of
small clusters, usually keeps them apart:


``` r
set.seed(101)
y <- rbind(matrix(rnorm(12000, mean = 0,  sd = 0.5), ncol = 6),
           matrix(rnorm(12000, mean = 8,  sd = 0.5), ncol = 6),
           matrix(rnorm(90,    mean = 50, sd = 0.1), ncol = 6))   # 15 outliers

emeans(y, 3, nepochs = 3)$size
#> [1] 1051 2015  949
emeans(y, 3, nepochs = 3, init = kmeanspp_init(y, 3), unused_threshold = 0)$size
#> [1] 2000 2000   15
```

## Which function do I need?

| Question | Function |
|:--|:--|
| Group the rows of a matrix | `emeans()` |
| See the batch size, the step and the plan before fitting | `emeans_recipe()` |
| Group by cosine similarity | `emeans(..., spherical = TRUE)` with rows of unit norm |
| Train on a random subset | `emeans(..., max_points_per_centroid = 256)` |
| Train on data that arrive in chunks | `emeans_begin()`, `emeans_accumulate()`, `emeans_update()`, `emeans_end_epoch()`, `emeans_finalize()` |
| Choose a better start | `kmeanspp_init()` |
| Assign new rows and measure the error | `predict()`, `nearest_centroid()`, `cluster_mse()` |
| Compare with k-means | `lloyd_kmeans()` |
| Repeat the results of Python | `emeans(..., rng = rng_numpy(seed))` |
| Read the algorithm in plain R | `emeans(..., engine = "R")` |

## Same results as the Python reference



The second part of the guide compares the port with `NumpyEmeans`, the reference implementation of
the authors in Faiss:

- **Same random numbers:** in 10 configurations that cover its options, at least
  99.998% of the labels match and no coordinate
  of a centroid differs by more than 2e-05. Python works in single precision
  and R in double.
- **Speed:** median seconds with 64 columns and all the threads of the machine:



|   Rows    | Groups | e-means, 3 passes: emeansRcpp | e-means, 3 passes: Python | k-means, 25 passes: emeansRcpp | k-means, 25 passes: Faiss |
|:---------:|:------:|:-----------------------------:|:-------------------------:|:------------------------------:|:-------------------------:|
|  300,000  |  512   |              0.7              |            0.9            |              2.1               |            4.0            |
| 1,000,000 | 1,024  |              2.7              |            4.4            |              12.6              |           24.8            |
| 3,000,000 | 1,024  |              7.1              |           15.3            |              37.6              |           85.4            |
| 1,000,000 | 4,096  |              7.4              |           13.5            |              53.5              |           104.5           |



Measured once per case (three times in the first) on an Apple M2 Max with R 4.5.3 and Python 3.11,
using version 0.1.0 of the package. Times change with the machine and between runs. The guide also shows the errors
reached and the fits with one and two passes.

If you come from Python, the translation is direct:

| `faiss.contrib.e_means` (Python) | emeansRcpp |
|:--|:--|
| `em = NumpyEmeans(d, k, nepochs=3, seed=1)`<br>`C, labels = em.train(x)` | `fit <- emeans(x, k, nepochs = 3, rng = rng_numpy(1))`<br>`fit$centers`, `fit$last_pass_cluster` |
| `em.assign(x_new)` | `predict(fit, x_new, distance = TRUE)` |
| `em.obj`, `em.iteration_stats` | `fit$obj`, `fit$iteration_stats` |
| `em.begin(n, C0)`, `em.accumulate(x_b)`, `em.update(stats)` | `s <- emeans_begin(n, C0)`, `emeans_accumulate(s, x_b)`, `emeans_update(s)` |

## Good to know

- **It pays off on large problems.** With few rows, or in two dimensions, `kmeans()` is enough and simpler.
- **It has local minima, like k-means.** Start with `kmeanspp_init()`, or try several seeds and keep
  the fit with the lowest `tot.withinss`.
- **You choose the number of groups.** e-means does not suggest it.
- **Scale the columns** when their units differ: distances depend on them.
- **The order matters with chunks.** Each batch should be a random sample; shuffle a sorted file first.
- **Not included:** GPU support and single-precision storage. R works in double precision.

The help page `?"emeansRcpp-package"` lists the differences from the CRAN package
[emeans](https://CRAN.R-project.org/package=emeans), which implements the basic algorithm.

## The guide

`vignette("emeansRcpp")` opens it, if you installed the package with its vignettes
([source](https://github.com/coforfe/emeansRcpp/blob/main/vignettes/emeansRcpp.Rmd)). It has two tabs:

| Part 1. How to use emeansRcpp | Part 2. Comparison with the Python reference |
|:--|:--|
| Minimal ideas and a first fit, step by step | How the port is built, line by line of the algorithm |
| What happens inside: recipe, batches and steps | Same random numbers, same result |
| Case A: reducing the colors of an image | Every option of the reference |
| Case B: many vectors, many groups | Following a divergence batch by batch |
| When the start fails | Independent random numbers |
| Working like `kmeans()`, and every option | Speed, up to three million vectors |
| Data that does not fit in memory | Translating Python code |
| Tips, common mistakes and exercises | Summary, glossary and references |

Questions and bugs: [open an issue](https://github.com/coforfe/emeansRcpp/issues).

## Credits

emeansRcpp is written by Carlos Ortega. It is an independent port, not affiliated with Meta or with
the authors of e-means, whose reference implementation is MIT-licensed
([details](https://github.com/coforfe/emeansRcpp/blob/main/inst/COPYRIGHTS)). If you use the method,
please cite their paper:

> Bessa, S., Mazaré, P.-E., Szilvasy, G., Touvron, H., Picard, D., Douze, M. and Jégou, H. (2026).
> e-means: outperforming k-means (in one-tenth the epochs).
> [doi:10.48550/arXiv.2611.09501](https://doi.org/10.48550/arXiv.2611.09501)

MIT © Carlos Ortega and Meta Platforms, Inc. and affiliates.
