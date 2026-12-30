// =============================================================================
// Núcleo C++ de emeans: asignar puntos al centroide más cercano y acumular,
// en la misma pasada, las cuentas n_j y las sumas s_j de cada cluster.
//
// Es la única parte que no está escrita en R. Hace lo mismo que el motor "R"
// (tcrossprod + max.col + rowsum), pero:
//   * multiplica por bloques con la BLAS de R (dgemm), sin materializar la
//     matriz completa de distancias;
//   * busca el mínimo de cada punto en paralelo con OpenMP;
//   * trabaja con los datos traspuestos (d x n): cada punto es una columna
//     contigua en memoria.
// Precisión: double, como el resto de R.
//
// Robustez: algunas BLAS optimizadas (p. ej. Accelerate de Apple) pueden leer
// unos bytes más allá del final de sus operandos. Si un operando termina justo
// en un límite de página, el proceso cae (EXC_BAD_ACCESS). Por eso dgemm solo
// recibe buffers propios con margen de relleno, y con d pequeño (d <= 8) los
// productos se calculan directamente, sin BLAS.
// =============================================================================
#define USE_FC_LEN_T
#include <Rcpp.h>
#include <R_ext/BLAS.h>
#include <vector>
#include <algorithm>
#ifdef _OPENMP
#include <omp.h>
#endif
#ifndef FCONE
#define FCONE
#endif
using namespace Rcpp;

static int resolve_threads(int threads) {
#ifdef _OPENMP
  return threads > 0 ? threads : omp_get_max_threads();
#else
  (void) threads;
  return 1;
#endif
}

// [[Rcpp::export(name = ".kernel_threads")]]
int kernel_threads(int threads = 0) {
  return resolve_threads(threads);
}

// Xt: datos traspuestos (d x n). idx: índices 1-based de los puntos.
// Ct: centroides traspuestos (d x k). threads: 0 = valor por defecto de OpenMP.
// ip = 0: distancia euclídea; dist es la distancia al cuadrado.
// ip = 1: producto escalar (modo esférico); gana el mayor producto y dist es
//         -2 * producto, como la referencia (objetivo = sum(2 + dist)).
// Devuelve label (1-based), dist, counts (n_j) y sums (d x k, s_j).
// [[Rcpp::export(name = ".assign_accumulate")]]
List assign_accumulate(const NumericMatrix& Xt, const IntegerVector& idx,
                       const NumericMatrix& Ct, int threads = 0, int chunk = 0,
                       int ip = 0) {
  const int d = Xt.nrow(), k = Ct.ncol(), B = idx.size();
  const R_xlen_t n = Xt.ncol();
  if (Ct.nrow() != d) stop("centroids and data must have the same dimension");
  if (k < 1) stop("at least one centroid is required");
  for (int t = 0; t < B; ++t)
    if (idx[t] < 1 || idx[t] > n) stop("index out of range");
  const int nth = resolve_threads(threads);
  (void) nth;                                  // sin OpenMP no se usa
  const double* X = Xt.begin();
  const double* C = Ct.begin();

  // Normas al cuadrado de los centroides.
  std::vector<double> cnorm(k);
  for (int j = 0; j < k; ++j) {
    double s = 0; const double* c = C + (size_t) j * d;
    for (int i = 0; i < d; ++i) s += c[i] * c[i];
    cnorm[j] = s;
  }
  // Bloques de puntos: la matriz de productos (k x cb) ocupa unos 32 MB.
  int cb = chunk > 0 ? chunk : std::max(256, (int) (4194304 / k));
  cb = std::max(1, std::min(cb, B));
  const size_t PAD = 64;                       // margen de relleno (doubles)
  const bool use_blas = d > 8;
  // Copia de los centroides con relleno: es el operando A de dgemm.
  std::vector<double> cpad(use_blas ? (size_t) d * k + PAD : 0, 0.0);
  if (use_blas) std::copy(C, C + (size_t) d * k, cpad.begin());

  IntegerVector label(B);
  NumericVector dist(B);
  int* lab = label.begin();
  double* dst = dist.begin();
  const int* ix = idx.begin();
  std::vector<double> xb((size_t) d * cb + PAD, 0.0), dots((size_t) k * cb + PAD, 0.0);
  const double one = 1.0, zero = 0.0;

  for (int b0 = 0; b0 < B; b0 += cb) {
    const int m = std::min(cb, B - b0);
    // 1) Reunir los puntos del bloque en memoria contigua (d x m).
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(static)
#endif
    for (int t = 0; t < m; ++t) {
      const double* src = X + (size_t) (ix[b0 + t] - 1) * d;
      std::copy(src, src + d, xb.begin() + (size_t) t * d);
    }
    // 2) Productos escalares C^T x (k x m): BLAS si d es grande, bucle directo si no.
    if (use_blas) {
      F77_CALL(dgemm)("T", "N", &k, &m, &d, &one, cpad.data(), &d, xb.data(), &d,
                      &zero, dots.data(), &k FCONE FCONE);
    } else {
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(static)
#endif
      for (int t = 0; t < m; ++t) {
        const double* x = xb.data() + (size_t) t * d;
        double* out = dots.data() + (size_t) t * k;
        for (int j = 0; j < k; ++j) {
          const double* c = C + (size_t) j * d;
          double s = 0; for (int i = 0; i < d; ++i) s += c[i] * x[i];
          out[j] = s;
        }
      }
    }
    // 3) argmin_j ||c_j||^2 - 2 c_j.x en paralelo; distancia = ||x||^2 + mínimo.
    //    Con ip = 1 la puntuación es -2 c_j.x (sin normas).
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(static)
#endif
    for (int t = 0; t < m; ++t) {
      const double* col = dots.data() + (size_t) t * k;
      int best = 0;
      double bv;
      if (ip) {                                  // dos bucles: sin ramas dentro
        bv = -2.0 * col[0];
        for (int j = 1; j < k; ++j) {
          const double v = -2.0 * col[j];
          if (v < bv) { bv = v; best = j; }
        }
      } else {
        bv = cnorm[0] - 2.0 * col[0];
        for (int j = 1; j < k; ++j) {
          const double v = cnorm[j] - 2.0 * col[j];
          if (v < bv) { bv = v; best = j; }
        }
      }
      lab[b0 + t] = best + 1;
      if (ip) {
        dst[b0 + t] = bv;
      } else {
        const double* x = xb.data() + (size_t) t * d;
        double xn = 0; for (int i = 0; i < d; ++i) xn += x[i] * x[i];
        dst[b0 + t] = std::max(0.0, xn + bv);
      }
    }
  }
  // 4) Cuentas y sumas por cluster (secuencial: O(B d), barato).
  IntegerVector counts(k);
  NumericMatrix sums(d, k);
  double* S = sums.begin();
  for (int t = 0; t < B; ++t) {
    const int j = lab[t] - 1;
    counts[j] += 1;
    const double* x = X + (size_t) (ix[t] - 1) * d;
    double* s = S + (size_t) j * d;
    for (int i = 0; i < d; ++i) s[i] += x[i];
  }
  return List::create(_["label"] = label, _["dist"] = dist,
                      _["counts"] = counts, _["sums"] = sums);
}

// Sumas de cuadrados de kmeans() sin copiar los datos.
// X: datos n x d (R, por columnas). C: centroides k x d. cl: etiquetas 1-based
// (NA se ignora). Devuelve withinss (k) y totss (respecto a la media de las
// filas con etiqueta), en doble precisión y con diferencias explícitas (sin la
// cancelación de ||x||^2 - ||media||^2 cuando los datos están lejos del origen).
// [[Rcpp::export(name = ".sum_squares")]]
List sum_squares(const NumericMatrix& X, const NumericMatrix& C,
                 const IntegerVector& cl, int threads = 0) {
  const R_xlen_t n = X.nrow();
  const int d = X.ncol(), k = C.nrow();
  if (C.ncol() != d) stop("centroids and data must have the same dimension");
  if (cl.size() != n) stop("one label per row is required");
  const int* lab = cl.begin();
  R_xlen_t m = 0;
  for (R_xlen_t i = 0; i < n; ++i) {
    if (lab[i] == NA_INTEGER) continue;
    if (lab[i] < 1 || lab[i] > k) stop("label out of range");
    ++m;
  }
  const int nth = resolve_threads(threads);
  (void) nth;
  // Cada columna es independiente: se reparten entre hilos y cada una deja su
  // aportación en una fila de 'part' (d x k) y en 'tot' (d); luego se suman.
  std::vector<double> part((size_t) d * k, 0.0), tot(d, 0.0);
  const double* XB = X.begin();
  const double* CB = C.begin();
#ifdef _OPENMP
#pragma omp parallel for num_threads(nth) schedule(dynamic)
#endif
  for (int j = 0; j < d; ++j) {
    const double* x = XB + (size_t) j * n;
    const double* c = CB + (size_t) j * k;
    double* w = part.data() + (size_t) j * k;
    double s = 0;
    for (R_xlen_t i = 0; i < n; ++i) if (lab[i] != NA_INTEGER) s += x[i];
    const double mu = m > 0 ? s / (double) m : 0.0;
    double t = 0;
    for (R_xlen_t i = 0; i < n; ++i) {
      const int l = lab[i];
      if (l == NA_INTEGER) continue;
      const double a = x[i] - mu, b = x[i] - c[l - 1];
      t += a * a;
      w[l - 1] += b * b;
    }
    tot[j] = t;
  }
  NumericVector within(k);
  double total = 0;
  for (int j = 0; j < d; ++j) {
    total += tot[j];
    const double* w = part.data() + (size_t) j * k;
    for (int l = 0; l < k; ++l) within[l] += w[l];
  }
  return List::create(_["withinss"] = within, _["totss"] = total);
}

// Native routines can only be called through their registered symbols.
// [[Rcpp::init]]
void force_registered_symbols(DllInfo* dll) {
  R_forceSymbols(dll, TRUE);
}
