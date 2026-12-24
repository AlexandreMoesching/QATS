// R interface to the QATS core (qats_core.h). The model is passed as views on
// the R objects, without copies.
#include <Rcpp.h>
#include <chrono>
#include "qats_core.h"
using namespace Rcpp;

namespace {

qats::Model make_model(const NumericVector& logPi, const NumericMatrix& qq,
                       const NumericMatrix& GG, const Nullable<IntegerMatrix>& ZZ,
                       IntegerMatrix& ZZ_keep) {
  qats::Model M;
  M.n = GG.ncol();
  M.m = GG.nrow();
  if (M.n < 1 || M.m < 1) stop("GG must have at least one row and one column.");
  if (logPi.size() != M.m || qq.nrow() != M.m || qq.ncol() != M.m)
    stop("logPi, qq and GG have incompatible dimensions.");
  M.logPi = logPi.begin();
  M.qq = qq.begin();
  M.GG = GG.begin();
  if (ZZ.isNotNull()) {
    ZZ_keep = IntegerMatrix(ZZ.get());
    if (ZZ_keep.nrow() != M.m || ZZ_keep.ncol() != M.n)
      stop("ZZ must have the dimensions of GG.");
    M.ZZ = ZZ_keep.begin();
  }
  return M;
}

}  // namespace

//' Quick Adaptive Ternary Segmentation, C++ core
//'
//' @param logPi Log-initial distribution (length m)
//' @param qq Log-transition matrix (m x m)
//' @param GG Cumulative log-emission densities (m x n)
//' @param ZZ Optional cumulative counts of zero emission densities (m x n);
//'   when given, GG holds the cumulative sums of the finite terms only
//' @param init_left Left end points (1-based, increasing, starting at 1) of the
//'   initial partition
//' @param d0 Smallest search interval of the optimistic search
//' @param n_seeds Number of seeds of the alternating search for H3
//' @param rotate Whether the searched functions are tilted
//' @param n_rep Number of repetitions for timing; each starts from the
//'   initial partition
//' @param expand Whether to return the decoded path (and time its expansion)
//' @param pairwise Search the 2-segment split separately for each ordered
//'   pair of states (experimental)
//' @param check Grid size of the check before accepting a window as constant
//'   (0: no check, the algorithm of the article)
//'
//' @return A list with the left end points \code{left} and states
//'   \code{state} (1-based) of the final partition, the log-probability
//'   \code{logp} of the decoded path and its number \code{n_zero} of
//'   zero-probability factors (\code{logp = -Inf} if positive), the time per
//'   repetition in seconds
//'   \code{time}, the number of windows examined \code{n_windows}, and, if
//'   requested, the path \code{xx}.
//' @keywords internal
// [[Rcpp::export]]
List qats_decode_cpp(const NumericVector& logPi, const NumericMatrix& qq,
                     const NumericMatrix& GG, Nullable<IntegerMatrix> ZZ,
                     const IntegerVector& init_left, int d0, int n_seeds,
                     bool rotate, int n_rep, bool expand,
                     bool pairwise = false, int check = 256) {
  IntegerMatrix ZZ_keep;
  const qats::Model M = make_model(logPi, qq, GG, ZZ, ZZ_keep);
  if (init_left.size() < 1 || init_left[0] != 1)
    stop("init_left must start at 1.");
  std::vector<int> left0(init_left.size());
  for (R_xlen_t u = 0; u < init_left.size(); u++) {
    left0[u] = init_left[u] - 1;
    if (u > 0 && left0[u] <= left0[u - 1]) stop("init_left must increase.");
    if (left0[u] >= M.n) stop("init_left must not exceed n.");
  }
  if (d0 < 1 || n_seeds < 1 || n_rep < 1) stop("d0, n_seeds and n_rep must be positive.");
  qats::Options opts;
  opts.d0 = d0;
  opts.n_seeds = n_seeds;
  opts.rotate = rotate;
  opts.pairwise = pairwise;
  if (check < 0) stop("check must be non-negative.");
  opts.check = check;
  qats::Workspace ws;
  qats::Segmentation seg;
  IntegerVector xx(expand ? M.n : 0);
  const auto start = std::chrono::steady_clock::now();
  for (int rep = 0; rep < n_rep; rep++) {
    qats::decode(M, opts, left0, ws, seg);
    if (expand) qats::expand(seg, M.n, xx.begin());
  }
  const auto stop_t = std::chrono::steady_clock::now();
  const double time = std::chrono::duration<double>(stop_t - start).count() / n_rep;
  IntegerVector left(seg.left.begin(), seg.left.end());
  IntegerVector state(seg.state.begin(), seg.state.end());
  List res = List::create(Named("left") = left + 1, Named("state") = state + 1,
                          Named("logp") = seg.logp, Named("time") = time,
                          Named("n_zero") = static_cast<double>(seg.n_zero),
                          Named("n_windows") = static_cast<double>(seg.n_windows));
  if (expand) res["xx"] = xx + 1;
  return res;
}

//' Log-probability of a path
//'
//' @param xx Path (1-based states, length n)
//' @inheritParams qats_decode_cpp
//' @return \eqn{\log P(X = x, Y = y)}
//' @keywords internal
// [[Rcpp::export]]
double path_logp_cpp(const IntegerVector& xx, const NumericVector& logPi,
                     const NumericMatrix& qq, const NumericMatrix& GG,
                     Nullable<IntegerMatrix> ZZ = R_NilValue) {
  IntegerMatrix ZZ_keep;
  const qats::Model M = make_model(logPi, qq, GG, ZZ, ZZ_keep);
  if (xx.size() != M.n) stop("xx must have length n.");
  std::vector<int> x(M.n);
  for (int k = 0; k < M.n; k++) {
    if (xx[k] < 1 || xx[k] > M.m) stop("xx must take values in 1, ..., m.");
    x[k] = xx[k] - 1;
  }
  return qats::path_logp(M, x.data());
}

//' Score maps on a window (for plots)
//'
//' @param l,r Window (0-based end points)
//' @param x0 State preceding the window (0-based; unused if l = 0)
//' @param m Number of states
//' @inheritParams qats_decode_cpp
//' @return H1 (scalar), H2 on the window (vector, NA where undefined) or H3 on
//'   the window (matrix, NA where undefined)
//' @name score_maps_cpp
//' @keywords internal
// [[Rcpp::export]]
double H1_dbl_cpp(int l, int r, int x0, int m, const NumericVector& logPi,
                  const NumericMatrix& qq, const NumericMatrix& GG,
                  Nullable<IntegerMatrix> ZZ = R_NilValue) {
  IntegerMatrix ZZ_keep;
  const qats::Model M = make_model(logPi, qq, GG, ZZ, ZZ_keep);
  return qats::Zeros::logp(qats::arg_h1<qats::Zeros>(M, {l, r, x0}).h);
}

//' @rdname score_maps_cpp
// [[Rcpp::export]]
NumericVector H2_vec_cpp(int l, int r, int x0, int m, const NumericVector& logPi,
                         const NumericMatrix& qq, const NumericMatrix& GG,
                         Nullable<IntegerMatrix> ZZ = R_NilValue) {
  IntegerMatrix ZZ_keep;
  const qats::Model M = make_model(logPi, qq, GG, ZZ, ZZ_keep);
  const qats::Window w{l, r, x0};
  qats::Scratch<qats::Zeros> s;
  s.resize(M.m);
  NumericVector res(r - l + 1, NA_REAL);
  for (int k = l + 1; k <= r; k++)
    res[k - l] = qats::Zeros::logp(qats::arg_h2<qats::Zeros>(M, w, k, s).h);
  return res;
}

//' @rdname score_maps_cpp
// [[Rcpp::export]]
NumericMatrix H3_mat_cpp(int l, int r, int x0, int m, const NumericVector& logPi,
                         const NumericMatrix& qq, const NumericMatrix& GG,
                         Nullable<IntegerMatrix> ZZ = R_NilValue) {
  IntegerMatrix ZZ_keep;
  const qats::Model M = make_model(logPi, qq, GG, ZZ, ZZ_keep);
  const qats::Window w{l, r, x0};
  qats::Scratch<qats::Zeros> s;
  s.resize(M.m);
  const int d = r - l + 1;
  NumericMatrix res(d, d);
  std::fill(res.begin(), res.end(), NA_REAL);
  for (int k1 = l + 1; k1 < r; k1++)
    for (int k2 = k1 + 1; k2 <= r; k2++)
      res(k1 - l, k2 - l) = qats::Zeros::logp(qats::arg_h3<qats::Zeros>(M, w, k1, k2, s).h);
  return res;
}
