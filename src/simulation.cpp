#include "simulation.h"
#include <vector>
using namespace Rcpp;
using namespace std::chrono;

namespace {

// QATS on a sampled HMM, timed over n_rep repetitions (each from the trivial
// partition, including the expansion of the path); the path is written to xx.
double time_qats(const par0& smp, int n, int m, const qats::Options& options,
                 int n_rep, arma::ivec& xx) {
  qats::Model model;
  model.n = n;
  model.m = m;
  model.logPi = smp.logPi.memptr();
  model.qq = smp.qq.memptr();
  model.GG = smp.GG.memptr();
  const std::vector<int> left0{0};
  qats::Workspace ws;
  qats::Segmentation seg;
  std::vector<int> path(n);
  const auto start = high_resolution_clock::now();
  for (int i = 0; i < n_rep; i++) {
    qats::decode(model, options, left0, ws, seg);
    qats::expand(seg, n, path.data());
  }
  const auto stop = high_resolution_clock::now();
  for (int k = 0; k < n; k++) xx[k] = path[k];
  return duration<double>(stop - start).count() / n_rep;
}

qats::Options make_options(int d0, int n_seeds, bool rotate, int check) {
  if (check < 0) Rcpp::stop("check must be non-negative.");
  qats::Options o;
  o.d0 = d0;
  o.n_seeds = n_seeds;
  o.rotate = rotate;
  o.check = check;
  return o;
}

}  // namespace

//' Generate a sample and estimate paths using QATS and different seeds
//'
//' @param n Length of the sequence
//' @param m Cardinality of the state space
//' @param Pi Initial state distribution
//' @param pp Transition matrix
//' @param mu Means of the normal emission distributions
//' @param sigma Standard deviations of the normal emission distributions
//' @param d0 Smallest search interval
//' @param n_seeds Number of seeds for the optimistic search
//' @param rotate Indicates whether or not the gain functions have to be rotated
//' @param n_rep Number of repetitions (for timing)
//' @param n_sim Number of simulations
//' @param check Grid size of the check before accepting a window as constant
//'   (default 256; 0 gives the algorithm of the article)
//'
//' @return A matrix containing estimation times and errors for QATS
//'
//' @keywords internal
//' @export
// [[Rcpp::export(name = "QATS_nseeds_norm")]]
arma::mat QATS_nseeds_norm_cpp(int n, int m,
                               const arma::vec& Pi, const arma::mat& pp,
                               const arma::vec& mu, const arma::vec& sigma,
                               int d0, arma::ivec n_seeds, bool rotate, int n_rep,
                               int n_sim, int check = 256) {
  par0 smp;
  arma::ivec xx(n);

  const int num_n_seeds = n_seeds.n_elem;
  arma::mat res(n_sim, 4 * num_n_seeds);

  for (int j = 0; j < n_sim; j++) {
    smp = sample_norm_HMM_cpp(n, m, Pi, pp, mu, sigma);

    for (int s = 0; s < num_n_seeds; s++) {
      const qats::Options options = make_options(d0, n_seeds[s], rotate, check);
      const double time = time_qats(smp, n, m, options, n_rep, xx);

      res.row(j).subvec(s*4, s*4 + 3) = {
        time,
        lp_norm_cpp(smp.xx, xx, n, 0),
        lp_norm_cpp(smp.xx, xx, n, 1),
        lp_norm_cpp(smp.xx, xx, n, 2)
      };
    }
  }
  return res;
}

//' Generate a sample and estimate paths using QATS and Viterbi
//'
//' @param n Length of the sequence
//' @param m Cardinality of the state space
//' @param Pi Initial state distribution
//' @param pp Transition matrix
//' @param mu Means of the normal emission distributions
//' @param sigma Standard deviations of the normal emission distributions
//' @param d0 Smallest search interval
//' @param n_seeds Number of seeds for the optimistic search
//' @param rotate Indicates whether or not the gain functions have to be rotated
//' @param n_rep Number of repetitions (for timing)
//' @param n_sim Number of simulations
//' @param check Grid size of the check before accepting a window as constant
//'   (default 256; 0 gives the algorithm of the article)
//'
//' @return A list containing estimation times and errors for both QATS and
//' Viterbi
//'
//' @keywords internal
//' @export
// [[Rcpp::export(name = "QATS_vs_Viterbi_norm")]]
List QATS_vs_Viterbi_norm_cpp(int n, int m,
                              const arma::vec& Pi, const arma::mat& pp,
                              const arma::vec& mu, const arma::vec& sigma,
                              int d0, int n_seeds, bool rotate, int n_rep,
                              int n_sim, int check = 256) {
  const qats::Options options = make_options(d0, n_seeds, rotate, check);
  par0 smp;
  arma::ivec xx(n);
  arma::imat zeta(m, n);
  arma::mat  rho(m, n);
  auto start = high_resolution_clock::now();
  auto stop  = high_resolution_clock::now();
  duration<double> time = stop - start;

  arma::mat res_Vit(n_sim, 4), res_QATS(n_sim, 4);

  for (int j = 0; j < n_sim; j++) {
    smp = sample_norm_HMM_cpp(n, m, Pi, pp, mu, sigma);

    // Viterbi
    start = high_resolution_clock::now();
    for (int i = 0; i < n_rep; i++) {
      Viterbi_cpp(xx, zeta, rho, n, m, smp.logPi, smp.qq, smp.g_mseq);
    }
    stop = high_resolution_clock::now();
    time = stop - start;
    res_Vit.row(j) = {time.count() / n_rep,
                      lp_norm_cpp(smp.xx, xx, n, 0),
                      lp_norm_cpp(smp.xx, xx, n, 1),
                      lp_norm_cpp(smp.xx, xx, n, 2)};

    // QATS
    res_QATS.row(j) = {time_qats(smp, n, m, options, n_rep, xx),
                       lp_norm_cpp(smp.xx, xx, n, 0),
                       lp_norm_cpp(smp.xx, xx, n, 1),
                       lp_norm_cpp(smp.xx, xx, n, 2)};
  }

  return List::create(Named("res_Vit")  = res_Vit,
                      Named("res_QATS") = res_QATS);
}

//' Generate a sample and estimate paths using QATS, PMAP and Viterbi
//'
//' @param n Length of the sequence
//' @param m Cardinality of the state space
//' @param Pi Initial state distribution
//' @param pp Transition matrix
//' @param mu Means of the normal emission distributions
//' @param sigma Standard deviations of the normal emission distributions
//' @param d0 Smallest search interval
//' @param n_seeds Number of seeds for the optimistic search
//' @param rotate Indicates whether or not the gain functions have to be rotated
//' @param n_rep Number of repetitions (for timing)
//' @param n_sim Number of simulations
//' @param check Grid size of the check before accepting a window as constant
//'   (default 256; 0 gives the algorithm of the article)
//'
//' @return A list containing estimation times and errors for QATS, Viterbi,
//' and PMAP
//'
//' @keywords internal
//' @export
// [[Rcpp::export(name = "compare_norm")]]
List compare_norm_cpp(int n, int m,
                      const arma::vec& Pi, const arma::mat& pp,
                      const arma::vec& mu, const arma::vec& sigma,
                      int d0, int n_seeds, bool rotate, int n_rep,
                      int n_sim, int check = 256) {
  const qats::Options options = make_options(d0, n_seeds, rotate, check);
  par0 smp;
  arma::ivec xx(n);
  arma::imat zeta(m, n);
  arma::mat  rho(m, n);
  arma::mat  alpha_hat(m, n), beta_hat(m, n);
  auto start = high_resolution_clock::now();
  auto stop  = high_resolution_clock::now();
  duration<double> time = stop - start;

  arma::mat res_Vit(n_sim, 4), res_PMAP(n_sim, 4), res_QATS(n_sim, 4);

  for (int j = 0; j < n_sim; j++) {
    smp = sample_norm_HMM_cpp(n, m, Pi, pp, mu, sigma);

    // Viterbi
    start = high_resolution_clock::now();
    for (int i = 0; i < n_rep; i++) {
      Viterbi_cpp(xx, zeta, rho, n, m, smp.logPi, smp.qq, smp.g_mseq);
    }
    stop = high_resolution_clock::now();
    time = stop - start;
    res_Vit.row(j) = {time.count() / n_rep,
                      lp_norm_cpp(smp.xx, xx, n, 0),
                      lp_norm_cpp(smp.xx, xx, n, 1),
                      lp_norm_cpp(smp.xx, xx, n, 2)};

    // PMAP (densities scaled per observation before the timer starts)
    const arma::mat f_scaled = scaled_densities(smp.g_mseq);
    start = high_resolution_clock::now();
    for (int i = 0; i < n_rep; i++) {
      PMAP_cpp(xx, alpha_hat, beta_hat, n, m,
               smp.Pi, smp.logPi, smp.pp, smp.qq, f_scaled, smp.g_mseq);
    }
    stop = high_resolution_clock::now();
    time = stop - start;
    res_PMAP.row(j) = {time.count() / n_rep,
                       lp_norm_cpp(smp.xx, xx, n, 0),
                       lp_norm_cpp(smp.xx, xx, n, 1),
                       lp_norm_cpp(smp.xx, xx, n, 2)};

    // QATS
    res_QATS.row(j) = {time_qats(smp, n, m, options, n_rep, xx),
                       lp_norm_cpp(smp.xx, xx, n, 0),
                       lp_norm_cpp(smp.xx, xx, n, 1),
                       lp_norm_cpp(smp.xx, xx, n, 2)};
  }

  return List::create(Named("res_Vit")  = res_Vit,
                      Named("res_PMAP") = res_PMAP,
                      Named("res_QATS") = res_QATS);
}

double lp_norm_cpp(const arma::ivec& xx_0, const arma::ivec& xx_1, int n, int p) {
  if (p > 0) {
    return pow(sum(pow(abs(arma::conv_to<arma::vec>::from(xx_1 - xx_0)), p)) / n, 1.0/p);
  } else {
    return (double)arma::accu(xx_1 != xx_0) / n;
  }
}
