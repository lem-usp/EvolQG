// This file calls LAPACK and BLAS directly and must not include RcppArmadillo,
// whose own declarations of the same routines conflict with R_ext/Lapack.h.
// The eigen decompositions dominate the cost from about 40 traits on, so the
// speed at that size is the speed of the LAPACK library R is linked to.
#ifndef USE_FC_LEN_T
#define USE_FC_LEN_T
#endif
#include <Rcpp.h>
#include <R_ext/BLAS.h>
#include <R_ext/Lapack.h>
#include <algorithm>
#include <vector>
#ifndef FCONE
#define FCONE
#endif

namespace {

// Symmetric eigen decomposition by divide and conquer (dsyevd), with the
// workspace allocated once for a given size. On return `a` holds the
// eigenvectors in its columns and `w` the eigenvalues, in increasing order.
class SymEigen {
public:
  explicit SymEigen(int p) : w(p), p_(p) {
    int info = 0, lwork = -1, liwork = -1, iquery = 0;
    double query = 0;
    F77_CALL(dsyevd)("V", "L", &p_, &query, &p_, w.data(), &query, &lwork, &iquery, &liwork,
                     &info FCONE FCONE);
    if (info != 0) Rcpp::stop("LAPACK workspace query failed");
    work_.resize(std::max(1, (int) query));
    iwork_.resize(std::max(1, iquery));
  }
  bool operator()(double* a) {
    int info = 0, lwork = work_.size(), liwork = iwork_.size();
    F77_CALL(dsyevd)("V", "L", &p_, a, &p_, w.data(), work_.data(), &lwork, iwork_.data(), &liwork,
                     &info FCONE FCONE);
    return info == 0;
  }
  std::vector<double> w;
private:
  int p_;
  std::vector<double> work_;
  std::vector<int> iwork_;
};

}

// Krzanowski shared subspace for every draw of a set of posterior samples.
//
// samples: a list with one array per population, each traits x traits x draws.
// For every draw the first k eigenvectors A_j of each population are stacked
// in A = [A_1 ... A_m], and H = A A' is the sum of the projectors A_j A_j'.
// With full = true the first k eigenvalues and eigenvectors (b) of H are also
// returned, with the squared cosines of the angles between each b and the
// subspace of each population, which are the column sums of (A_j' b)^2.
// Only the lower triangle of every matrix is read.
// [[Rcpp::export(name = ".krz_sample_cpp")]]
Rcpp::List krz_sample_cpp(const Rcpp::List& samples, int k, bool full) {
  const int m = samples.size();
  if (m < 1) Rcpp::stop("at least one sample is needed");
  std::vector<Rcpp::NumericVector> x;
  x.reserve(m);
  int p = 0, n = 0;
  for (int j = 0; j < m; ++j) {
    if (TYPEOF(samples[j]) != REALSXP) Rcpp::stop("samples must be arrays of doubles");
    Rcpp::NumericVector s(samples[j]);
    if (!s.hasAttribute("dim")) Rcpp::stop("samples must be traits x traits x draws arrays");
    Rcpp::IntegerVector d = s.attr("dim");
    if (d.size() != 3 || d[0] != d[1]) Rcpp::stop("samples must be traits x traits x draws arrays");
    if (j == 0) { p = d[0]; n = d[2]; }
    else if (d[0] != p || d[2] != n) Rcpp::stop("samples must have the same dimensions");
    x.push_back(s);
  }
  if (p < 1 || k < 1 || k > p) Rcpp::stop("k must be between 1 and the number of traits");

  const R_xlen_t pp = (R_xlen_t) p * p;
  const int mk = m * k;
  const double zero = 0.0, one = 1.0;
  Rcpp::NumericVector H(Rcpp::Dimension(p, p, n));
  Rcpp::NumericMatrix values(full ? n : 0, full ? k : 0);
  Rcpp::NumericVector vectors, cos2;
  if (full) {
    vectors = Rcpp::NumericVector(Rcpp::Dimension(p, k, n));
    cos2 = Rcpp::NumericVector(Rcpp::Dimension(n, m, k));
  }
  SymEigen eig(p);
  std::vector<double> S(pp), A((R_xlen_t) p * mk), C((R_xlen_t) mk * k);

  for (int i = 0; i < n; ++i) {
    if (i % 64 == 0) Rcpp::checkUserInterrupt();
    for (int j = 0; j < m; ++j) {
      const double* xi = x[j].begin() + i * pp;
      std::copy(xi, xi + pp, S.begin());
      if (!eig(S.data())) Rcpp::stop("eigen decomposition failed (population %d, draw %d)", j + 1, i + 1);
      // eigenvalues come in increasing order: the first k are the last columns
      for (int e = 0; e < k; ++e)
        std::copy(S.begin() + (R_xlen_t) (p - 1 - e) * p, S.begin() + (R_xlen_t) (p - e) * p,
                  A.begin() + (R_xlen_t) (j * k + e) * p);
    }
    double* Hi = H.begin() + i * pp;
    F77_CALL(dsyrk)("L", "N", &p, &mk, &one, A.data(), &p, &zero, Hi, &p FCONE FCONE);
    for (int c = 1; c < p; ++c)
      for (int r = 0; r < c; ++r) Hi[r + (R_xlen_t) c * p] = Hi[c + (R_xlen_t) r * p];
    if (!full) continue;

    std::copy(Hi, Hi + pp, S.begin());
    if (!eig(S.data())) Rcpp::stop("eigen decomposition of H failed (draw %d)", i + 1);
    double* b = vectors.begin() + (R_xlen_t) i * p * k;
    for (int e = 0; e < k; ++e) {
      std::copy(S.begin() + (R_xlen_t) (p - 1 - e) * p, S.begin() + (R_xlen_t) (p - e) * p,
                b + (R_xlen_t) e * p);
      values(i, e) = eig.w[p - 1 - e];
    }
    // C = A' b, (m k) x k
    F77_CALL(dgemm)("T", "N", &mk, &k, &p, &one, A.data(), &p, b, &p, &zero, C.data(), &mk
                    FCONE FCONE);
    for (int e = 0; e < k; ++e)
      for (int j = 0; j < m; ++j) {
        double acc = 0;
        const double* c = C.data() + (R_xlen_t) e * mk + j * k;
        for (int l = 0; l < k; ++l) acc += c[l] * c[l];
        cos2[i + (R_xlen_t) n * (j + (R_xlen_t) m * e)] = acc;
      }
  }
  if (!full) return Rcpp::List::create(Rcpp::Named("H") = H);
  return Rcpp::List::create(Rcpp::Named("H") = H, Rcpp::Named("values") = values,
                            Rcpp::Named("vectors") = vectors, Rcpp::Named("cos2") = cos2);
}

// diag(V' H_i V) for every slice of H: the variance of each H along the columns of V.
// H is traits x traits x draws with symmetric slices, V is traits x q.
// [[Rcpp::export(name = ".krz_H_val_cpp")]]
Rcpp::NumericMatrix krz_H_val_cpp(const Rcpp::NumericVector& H, const Rcpp::NumericMatrix& V) {
  if (!H.hasAttribute("dim")) Rcpp::stop("H must be a traits x traits x draws array");
  Rcpp::IntegerVector d = H.attr("dim");
  if (d.size() != 3 || d[0] != d[1] || d[0] != V.nrow()) Rcpp::stop("H and V do not conform");
  int p = d[0], q = V.ncol();
  const int n = d[2];
  const R_xlen_t pp = (R_xlen_t) p * p;
  const double zero = 0.0, one = 1.0;
  Rcpp::NumericMatrix out(n, q);
  if (p < 1 || q < 1) return out;
  std::vector<double> HV((R_xlen_t) p * q);
  for (int i = 0; i < n; ++i) {
    if (i % 64 == 0) Rcpp::checkUserInterrupt();
    F77_CALL(dsymm)("L", "L", &p, &q, &one, H.begin() + i * pp, &p, V.begin(), &p, &zero,
                    HV.data(), &p FCONE FCONE);
    for (int c = 0; c < q; ++c) {
      double acc = 0;
      const double* v = V.begin() + (R_xlen_t) c * p;
      const double* h = HV.data() + (R_xlen_t) c * p;
      for (int r = 0; r < p; ++r) acc += v[r] * h[r];
      out(i, c) = acc;
    }
  }
  return out;
}
