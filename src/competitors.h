#pragma once
#include <RcppArmadillo.h>
#include <chrono>
#include <cmath>
#include <vector>
// [[Rcpp::depends(RcppArmadillo)]]
// [[Rcpp::plugins("cpp17")]]

Rcpp::List Viterbi_timer_cpp(int n_rep,
                       int n,
                       int m,
                       const arma::vec& logPi,
                       const arma::mat& qq,
                       const arma::mat& g_mseq);

void Viterbi_cpp(arma::ivec& xx,
                 arma::imat& zeta,
                 arma::mat& rho,
                 int n,
                 int m,
                 const arma::vec& logPi,
                 const arma::mat& qq,
                 const arma::mat& g_mseq);

arma::mat log_smoothing(int n,
                        int m,
                        const arma::vec& logPi,
                        const arma::mat& qq,
                        const arma::mat& g_mseq);

arma::mat scaled_densities(const arma::mat& g_mseq);

arma::vec G_classifier_cpp(double C1,
                           double C2,
                           double C3,
                           double C4,
                           int n,
                           int m,
                           const arma::vec& Pi,
                           const arma::vec& logPi,
                           const arma::mat& pp,
                           const arma::mat& qq,
                           const arma::mat& g_mseq);

Rcpp::List PMAP_timer_cpp(int n_rep,
                    int n,
                    int m,
                    const arma::vec& Pi,
                    const arma::vec& logPi,
                    const arma::mat& pp,
                    const arma::mat& qq,
                    const arma::mat& g_mseq);

void PMAP_cpp(arma::ivec& xx,
              arma::mat& alpha_hat,
              arma::mat& beta_hat,
              int n,
              int m,
              const arma::vec& Pi,
              const arma::vec& logPi,
              const arma::mat& pp,
              const arma::mat& qq,
              const arma::mat& f,
              const arma::mat& g_mseq);

arma::mat K_segmentation_cpp(int K_max,
                             int n,
                             int m,
                             const arma::vec& logPi,
                             const arma::mat& qq,
                             const arma::mat& g_mseq);
