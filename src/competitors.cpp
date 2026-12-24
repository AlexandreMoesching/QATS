#include "competitors.h"
using namespace Rcpp;
using namespace std::chrono;

//' Viterbi decoder, timing in C++
//'
//' @param n_rep Number of repetitions (for timing)
//' @param n Length of the observation sequence
//' @param m Cardinality of the state space
//' @param logPi Initial log-distribution
//' @param qq Log-transition matrix
//' @param g_mseq Log-densities of the emission distributions
//'
//' @return Estimated sequence
//' @keywords internal
// [[Rcpp::export]]
List Viterbi_timer_cpp(int n_rep,
                       int n, int m,
                       const arma::vec& logPi,
                       const arma::mat& qq,
                       const arma::mat& g_mseq) {
  arma::ivec xx(n, arma::fill::zeros);
  arma::imat zeta(m, n);
  arma::mat  rho(m, n);
  auto start = high_resolution_clock::now();
  for (int i = 0; i < n_rep; i++) {
    Viterbi_cpp(xx, zeta, rho, n, m, logPi, qq, g_mseq);
  }
  auto stop = high_resolution_clock::now();
  duration<double>             time_s  = stop - start;
  duration<double, std::micro> time_ms = stop - start;
  return List::create(Named("xx")      = xx + 1,
                      Named("time")    = time_s.count()  / n_rep,
                      Named("time_ms") = time_ms.count() / n_rep);
}

//' Viterbi decoder
//'
//' @param xx Pre-declared sequence to be updated
//' @param zeta Back-pointer matrix (m x n)
//' @param rho Score matrix (m x n)
//' @param n Length of the observation sequence
//' @param m Cardinality of the state space
//' @param logPi Initial log-distribution
//' @param qq Log-transition matrix
//' @param g_mseq Log-densities of the emission distributions
//'
//' @return Updates xx, zeta, and rho in place
//' @keywords internal
// [[Rcpp::export]]
void Viterbi_cpp(arma::ivec& xx,
                 arma::imat& zeta,
                 arma::mat& rho,
                 int n, int m,
                 const arma::vec& logPi,
                 const arma::mat& qq,
                 const arma::mat& g_mseq) {
  // Forward pass
  for (int j = 0; j < m; j++) rho(j, 0) = logPi(j) + g_mseq(j, 0);
  if (n > 1) {
    for (int k = 1; k < n; k++) {
      for (int i = 0; i < m; i++) {
        // Single pass: find argmax_j and max_j of rho(j, k-1) + qq(j, i)
        int    best_j   = 0;
        double best_val = rho(0, k - 1) + qq(0, i);
        for (int j = 1; j < m; j++) {
          const double val = rho(j, k - 1) + qq(j, i);
          if (val > best_val) { best_val = val; best_j = j; }
        }
        zeta(i, k - 1) = best_j;
        rho(i, k)      = best_val + g_mseq(i, k);
      }
    }
  }
  // Backward pass
  xx[n - 1] = rho.col(n - 1).index_max();
  if (n > 1) {
    for (int k = n - 2; k >= 0; k--) {
      xx[k] = zeta(xx[k + 1], k);
    }
  }
}

// ── Posterior marginals ──────────────────────────────────────────────────────

namespace {

// Smallest normaliser or posterior value that the scaled forward-backward pass
// accepts. Above it, entries that underflowed to zero cannot change the result;
// below it the pass is redone in log space.
const double kTiny = 1e-280;

// log(sum(exp(v[0..m-1]))); -Inf if every entry is -Inf
inline double log_sum_exp(const double* v, int m) {
  double mx = v[0];
  for (int j = 1; j < m; j++) if (v[j] > mx) mx = v[j];
  if (mx == -arma::datum::inf) return mx;
  double s = 0.0;
  for (int j = 0; j < m; j++) s += std::exp(v[j] - mx);
  return mx + std::log(s);
}

} // namespace

// Log posterior marginals log P(X_k = i | Y), by a forward-backward pass in
// log space (O(n m^2) exponentials). Zero probabilities (-Inf entries) are
// allowed; stops if the observations have probability zero.
arma::mat log_smoothing(int n, int m,
                        const arma::vec& logPi,
                        const arma::mat& qq,
                        const arma::mat& g_mseq) {
  arma::mat la(m, n), lb(m, n);
  std::vector<double> buf(m);
  // Forward: la(., k) = log P(X_k = . | Y_1..Y_k)
  for (int k = 0; k < n; k++) {
    for (int i = 0; i < m; i++) {
      double pred = logPi(i);
      if (k > 0) {
        for (int j = 0; j < m; j++) buf[j] = la(j, k - 1) + qq(j, i);
        pred = log_sum_exp(buf.data(), m);
      }
      la(i, k) = pred + g_mseq(i, k);
    }
    const double c = log_sum_exp(la.colptr(k), m);
    if (c == -arma::datum::inf) {
      Rcpp::stop("The observations have probability zero under the model "
                 "(from observation %d on).", k + 1);
    }
    la.col(k) -= c;
  }
  // Backward: lb(., k) = log P(Y_{k+1}..Y_n | X_k = .), up to a constant
  lb.col(n - 1).zeros();
  for (int k = n - 2; k >= 0; k--) {
    for (int i = 0; i < m; i++) {
      for (int j = 0; j < m; j++) buf[j] = qq(i, j) + g_mseq(j, k + 1) + lb(j, k + 1);
      lb(i, k) = log_sum_exp(buf.data(), m);
    }
    lb.col(k) -= lb.col(k).max();   // finite, since P(Y) > 0
  }
  arma::mat lp = la + lb;
  for (int k = 0; k < n; k++) lp.col(k) -= log_sum_exp(lp.colptr(k), m);
  return lp;
}

// Emission densities scaled per observation, f(j, k) = exp(g(j, k) - max_i g(i, k)),
// so that the largest is 1 (a column of zeros if every density is zero).
// Posterior marginals do not depend on this scaling.
arma::mat scaled_densities(const arma::mat& g_mseq) {
  const int m = g_mseq.n_rows, n = g_mseq.n_cols;
  arma::mat f(m, n);
  for (int k = 0; k < n; k++) {
    const double mx = g_mseq.col(k).max();
    if (mx == -arma::datum::inf) { f.col(k).zeros(); continue; }
    for (int j = 0; j < m; j++) f(j, k) = std::exp(g_mseq(j, k) - mx);
  }
  return f;
}

//' G-classifier
//'
//' Maximises C1 sum_k log P(X_k = x_k | Y) + C2 log P(X = x, Y)
//' + C3 sum_k log P(X_k = x_k) + C4 log P(X = x) by dynamic programming
//' (Lember and Koloydenko, 2014, eq. 18 and recursion 23). A term whose
//' constant is 0 is left out.
//'
//' @param C1 Constant 1
//' @param C2 Constant 2
//' @param C3 Constant 3
//' @param C4 Constant 4
//' @param n Length of the observation sequence
//' @param m Cardinality of the state space
//' @param Pi Initial distribution
//' @param logPi Initial log-distribution
//' @param pp Transition matrix
//' @param qq Log-transition matrix
//' @param g_mseq Log-densities of the emission distributions
//'
//' @return Estimated sequence
//' @keywords internal
// [[Rcpp::export]]
arma::vec G_classifier_cpp(double C1, double C2, double C3, double C4,
                           int n, int m,
                           const arma::vec& Pi, const arma::vec& logPi,
                           const arma::mat& pp, const arma::mat& qq,
                           const arma::mat& g_mseq) {
  const double C24 = C2 + C4;
  // Per-time scores gamma_k(j) = C1 log P(X_k = j | Y) + C2 log f_j(Y_k)
  //                             + C3 log P(X_k = j)
  arma::mat hh(m, n, arma::fill::zeros);
  if (C1 > 0) hh += C1 * log_smoothing(n, m, logPi, qq, g_mseq);
  if (C2 > 0) hh += C2 * g_mseq;
  if (C3 > 0) {
    // Prior marginals P(X_k = .), propagated by plain loops (no BLAS call)
    arma::vec prob_x = Pi, next(m);
    hh.col(0) += C3 * logPi;
    for (int k = 1; k < n; k++) {
      for (int i = 0; i < m; i++) {
        double s = 0.0;
        for (int j = 0; j < m; j++) s += pp(j, i) * prob_x(j);
        next(i) = s;
      }
      prob_x = next;
      for (int i = 0; i < m; i++) hh(i, k) += C3 * std::log(prob_x(i));
    }
  }
  // Dynamic programming: delta_1(j) = (C2 + C4) log Pi_j + gamma_1(j),
  // delta_k(j) = max_i [delta_{k-1}(i) + (C2 + C4) log p_ij] + gamma_k(j)
  arma::mat rho(m, n), zeta(m, n);
  rho.col(0) = hh.col(0);
  if (C24 > 0) rho.col(0) += C24 * logPi;
  for (int k = 1; k < n; k++) {
    for (int i = 0; i < m; i++) {
      int    best_j   = 0;
      double best_val = rho(0, k - 1) + (C24 > 0 ? C24 * qq(0, i) : 0.0);
      for (int j = 1; j < m; j++) {
        const double val = rho(j, k - 1) + (C24 > 0 ? C24 * qq(j, i) : 0.0);
        if (val > best_val) { best_val = val; best_j = j; }
      }
      zeta(i, k - 1) = best_j;
      rho(i, k)      = best_val + hh(i, k);
    }
  }
  // Backtracking
  arma::vec xx(n);
  xx[n - 1] = rho.col(n - 1).index_max();
  for (int k = n - 2; k >= 0; k--) xx[k] = zeta(xx[k + 1], k);
  return xx + 1;
}

//' PMAP-classifier, timing in C++
//'
//' The scaled emission densities are computed before the timer starts.
//'
//' @param n_rep Number of repetitions (for timing)
//' @param n Length of the observation sequence
//' @param m Cardinality of the state space
//' @param Pi Initial distribution
//' @param logPi Initial log-distribution
//' @param pp Transition matrix
//' @param qq Log-transition matrix
//' @param g_mseq Log-densities of the emission distributions
//'
//' @return Estimated sequence
//' @keywords internal
// [[Rcpp::export]]
List PMAP_timer_cpp(int n_rep,
                    int n, int m,
                    const arma::vec& Pi, const arma::vec& logPi,
                    const arma::mat& pp, const arma::mat& qq,
                    const arma::mat& g_mseq) {
  const arma::mat f = scaled_densities(g_mseq);
  arma::ivec xx(n, arma::fill::zeros);
  arma::mat alpha_hat(m, n), beta_hat(m, n);
  auto start = high_resolution_clock::now();
  for (int i = 0; i < n_rep; i++) {
    PMAP_cpp(xx, alpha_hat, beta_hat, n, m, Pi, logPi, pp, qq, f, g_mseq);
  }
  auto stop = high_resolution_clock::now();
  duration<double>             time_s  = stop - start;
  duration<double, std::micro> time_ms = stop - start;
  return List::create(Named("xx")      = xx + 1,
                      Named("time")    = time_s.count()  / n_rep,
                      Named("time_ms") = time_ms.count() / n_rep);
}

// Scaled forward-backward pass for PMAP on the scaled densities f. The
// forward variables are normalised to sum 1 and the backward variables to
// maximum 1 at each step, so neither overflows. Returns false, without
// finishing, if a normaliser or the largest posterior weight at some time is
// below kTiny, where entries that underflowed to zero could matter.
static bool pmap_scaled(arma::ivec& xx,
                        arma::mat& alpha_hat,
                        arma::mat& beta_hat,
                        int n, int m,
                        const arma::vec& Pi,
                        const arma::mat& pp,
                        const arma::mat& f) {
  // Forward pass: alpha_hat(., k) = P(X_k = . | Y_1..Y_k)
  double c = 0.0;
  for (int i = 0; i < m; i++) {
    alpha_hat(i, 0) = f(i, 0) * Pi(i);
    c += alpha_hat(i, 0);
  }
  if (!(c > kTiny)) return false;
  for (int i = 0; i < m; i++) alpha_hat(i, 0) /= c;
  for (int k = 1; k < n; k++) {
    c = 0.0;
    for (int i = 0; i < m; i++) {
      double s = 0.0;
      for (int j = 0; j < m; j++) s += pp(j, i) * alpha_hat(j, k - 1);
      alpha_hat(i, k) = f(i, k) * s;
      c += alpha_hat(i, k);
    }
    if (!(c > kTiny)) return false;
    for (int i = 0; i < m; i++) alpha_hat(i, k) /= c;
  }
  // Backward pass: beta_hat(., k) proportional to P(Y_{k+1}..Y_n | X_k = .)
  for (int i = 0; i < m; i++) beta_hat(i, n - 1) = 1.0;
  for (int k = n - 2; k >= 0; k--) {
    double d = 0.0;
    for (int i = 0; i < m; i++) {
      double s = 0.0;
      for (int j = 0; j < m; j++) s += pp(i, j) * f(j, k + 1) * beta_hat(j, k + 1);
      beta_hat(i, k) = s;
      if (s > d) d = s;
    }
    if (!(d > kTiny)) return false;
    for (int i = 0; i < m; i++) beta_hat(i, k) /= d;
  }
  // Pointwise maximum of the posterior, proportional to alpha_hat * beta_hat
  for (int k = 0; k < n; k++) {
    int    best_j   = 0;
    double best_val = alpha_hat(0, k) * beta_hat(0, k);
    for (int j = 1; j < m; j++) {
      const double val = alpha_hat(j, k) * beta_hat(j, k);
      if (val > best_val) { best_val = val; best_j = j; }
    }
    if (!(best_val > kTiny)) return false;
    xx[k] = best_j;
  }
  return true;
}

// PMAP-classifier: xx[k] = argmax_i P(X_k = i | Y) (0-based states).
// Runs the scaled pass on the scaled densities f, and the pass in log space
// on g_mseq when the scaled one could be inaccurate.
void PMAP_cpp(arma::ivec& xx,
              arma::mat& alpha_hat,
              arma::mat& beta_hat,
              int n, int m,
              const arma::vec& Pi, const arma::vec& logPi,
              const arma::mat& pp, const arma::mat& qq,
              const arma::mat& f, const arma::mat& g_mseq) {
  if (pmap_scaled(xx, alpha_hat, beta_hat, n, m, Pi, pp, f)) return;
  const arma::mat lp = log_smoothing(n, m, logPi, qq, g_mseq);
  for (int k = 0; k < n; k++) xx[k] = lp.col(k).index_max();
}

//' K-segmentation
//'
//' @param K_max Maximum number of constant pieces
//' @param n Length of the observation sequence
//' @param m Cardinality of the state space
//' @param logPi Initial log-distribution
//' @param qq Log-transition matrix
//' @param g_mseq Log-densities of the emission distributions
//'
//' @return Estimated sequences
//' @keywords internal
// [[Rcpp::export]]
arma::mat K_segmentation_cpp(int K_max, int n, int m,
                             const arma::vec& logPi,
                             const arma::mat& qq,
                             const arma::mat& g_mseq) {
  int i_max, s_max, t;
  double curr_max, tmp;
  arma::mat xx(K_max, n), ss(K_max, n);
  arma::cube gamma(m, n, K_max, arma::fill::value(R_NegInf));
  arma::cube delta_x(m, n, K_max), delta_s(m, n, K_max);
  // Forward pass
  gamma.slice(0).col(0) = g_mseq.col(0) + logPi;
  if (n > 1) {
    for (int k = 1; k < n; k++) {
      for (int i = 0; i < m; i++) {
        for (int s = 0; s < K_max; s++) {
          curr_max = R_NegInf; i_max = i; s_max = s;
          for (int j = 0; j < m; j++) {
            t = (j == i) ? s : s - 1;
            tmp = (t >= 0) ? gamma(j, k-1, t) + qq(j, i) : R_NegInf;
            if (tmp > curr_max) { curr_max = tmp; i_max = j; s_max = t; }
          }
          gamma(i, k, s)   = curr_max + g_mseq(i, k);
          delta_x(i, k, s) = i_max;
          delta_s(i, k, s) = s_max;
        }
      }
    }
  }
  // Backward pass
  for (int K = 0; K < K_max; K++) {
    xx(K, n-1) = gamma.slice(K).col(n-1).index_max();
    ss(K, n-1) = K;
  }
  for (int k = n-2; k >= 0; k--) {
    for (int K = 0; K < K_max; K++) {
      xx(K, k) = delta_x(xx(K, k+1), k+1, ss(K, k+1));
      ss(K, k) = delta_s(xx(K, k+1), k+1, ss(K, k+1));
    }
  }
  return xx + 1;
}
