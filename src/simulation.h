#pragma once
#include "sample.h"
#include "qats_core.h"
#include "competitors.h"

arma::mat QATS_nseeds_norm_cpp(int n, int m,
                               const arma::vec& Pi, const arma::mat& pp,
                               const arma::vec& mu, const arma::vec& sigma,
                               int d0, arma::ivec n_seeds, bool rotate, int n_rep,
                               int n_sim);
Rcpp::List QATS_vs_Viterbi_norm_cpp(int n, int m,
                              const arma::vec& Pi, const arma::mat& pp,
                              const arma::vec& mu, const arma::vec& sigma,
                              int d0, int n_seeds, bool rotate, int n_rep,
                              int n_sim);
Rcpp::List compare_norm_cpp(int n, int m,
                      const arma::vec& Pi, const arma::mat& pp,
                      const arma::vec& mu, const arma::vec& sigma,
                      int d0, int n_seeds, bool rotate, int n_rep,
                      int n_sim);
double lp_norm_cpp(const arma::ivec& xx_0, const arma::ivec& xx_1, int n, int p);
