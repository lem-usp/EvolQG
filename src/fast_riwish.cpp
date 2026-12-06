// Calls LAPACK and BLAS directly: do not include RcppArmadillo here (see fast_krz.cpp).
#ifndef USE_FC_LEN_T
#define USE_FC_LEN_T
#endif
#include <Rcpp.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>
#include <algorithm>
#include <cmath>
#include <vector>
#ifndef FCONE
#define FCONE
#endif

// n draws from an inverse Wishart with df degrees of freedom, as a p x p x n array.
// root is the upper Cholesky factor of the inverse of the scale matrix.
//
// Every draw uses the Bartlett decomposition: B is upper triangular with
// sqrt(chi-square(df - i)) on the diagonal and standard normals above it, and
// the draw is the inverse of (B root)'(B root). Random numbers are taken in the
// order of .riwish() in R/utils.R (the p chi-squares, then the normals column
// by column), so a seeded run gives the same draws as a loop over .riwish().
// [[Rcpp::export(name = ".riwish_cpp")]]
Rcpp::NumericVector riwish_cpp(int n, double df, const Rcpp::NumericMatrix& root) {
  int p = root.nrow();
  if (p < 1 || root.ncol() != p) Rcpp::stop("root must be a square matrix");
  if (n < 0) Rcpp::stop("n must not be negative");
  if (df < p) Rcpp::stop("inverse Wishart degrees of freedom must be at least the dimension");
  const R_xlen_t pp = (R_xlen_t) p * p;
  const double one = 1.0;
  Rcpp::NumericVector out(Rcpp::Dimension(p, p, n));
  std::vector<double> B(pp, 0.0);
  Rcpp::RNGScope scope;
  for (int i = 0; i < n; ++i) {
    if (i % 64 == 0) Rcpp::checkUserInterrupt();
    double* T = out.begin() + i * pp;
    for (int j = 0; j < p; ++j) B[j + (R_xlen_t) j * p] = std::sqrt(R::rchisq(df - j));
    for (int c = 1; c < p; ++c)
      for (int r = 0; r < c; ++r) B[r + (R_xlen_t) c * p] = norm_rand();
    // T = B root, upper triangular
    std::copy(root.begin(), root.end(), T);
    F77_CALL(dtrmm)("L", "U", "N", "N", &p, &p, &one, B.data(), &p, T, &p
                    FCONE FCONE FCONE FCONE);
    // inverse of T'T from its triangular factor
    int info = 0;
    F77_CALL(dpotri)("U", &p, T, &p, &info FCONE);
    if (info != 0) Rcpp::stop("inverse Wishart draw %d is singular", i + 1);
    for (int c = 1; c < p; ++c)
      for (int r = 0; r < c; ++r) T[c + (R_xlen_t) r * p] = T[r + (R_xlen_t) c * p];
  }
  return out;
}
