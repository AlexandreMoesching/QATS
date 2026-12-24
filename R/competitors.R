#' Viterbi decoder, R version
#'
#' @param par Model parameters
#'
#' @return Estimated sequence, its probability and estimation time
#' @export
Viterbi.R <- function(par) {
  # Load some variables
  m <- par$m
  mseq <- par$mseq
  n <- par$n
  logPi <- par$logPi
  qq <- par$qq
  g_mseq <- par$g_mseq

  # Start timer
  time <- Sys.time()

  # Start estimation
  zeta <- matrix(0, nrow = m, ncol = n)
  rho <- logPi + g_mseq[, 1]
  rho.new <- rho
  if (n > 1) {
    for (k in 2:n) {
      for (i in mseq) {
        tmp <- rho + qq[, i]
        zeta[i, k - 1] <- which.max(tmp)
        rho.new[i] <- max(tmp) + g_mseq[i, k]
      }
      rho <- rho.new
    }
  }
  zeta[, n] <- which.max(rho)
  xx <- rep(0, n)
  xx[n] <- zeta[1, n]
  if (n > 1) {
    for (k in (n - 1):1) {
      xx[k] <- zeta[xx[k + 1], k]
    }
  }

  # End timer
  time <- difftime(Sys.time(), time, units = "secs")

  # Compute path probability
  logp <- .path_logp(xx, par)
  return(list(
    xx = xx,
    logp = logp,
    time = time
  ))
}

#' Viterbi decoder, C++ version
#'
#' @param par Model parameters
#' @param n.rep Number of repetition (for timing)
#'
#' @return Estimated sequence, its probability and estimation time
#' @export
Viterbi.CPP <- function(par, n.rep = 1) {
  # Load some variables
  m <- par$m
  n <- par$n
  logPi <- par$logPi
  qq <- par$qq
  g_mseq <- par$g_mseq

  # Start estimation
  res <- Viterbi_timer_cpp(n.rep, n, m, logPi, qq, g_mseq)

  # Compute path probability
  logp <- .path_logp(c(res$xx), par)
  return(list(
    xx = c(res$xx),
    logp = logp,
    time = res$time,
    time_ms = res$time_ms
  ))
}

# ── Helpers for the G-classifier and PMAP ────────────────────────────────────

# Checks the constants of the G-classifier: finite, non-negative, not all zero
# (Lember and Koloydenko, 2014, eq. 18).
.check_G_constants <- function(C1, C2, C3, C4) {
  C <- c(C1, C2, C3, C4)
  if (!is.numeric(C) || length(C) != 4L || anyNA(C) || any(!is.finite(C)) ||
      any(C < 0) || sum(C) == 0) {
    stop("C1, C2, C3 and C4 must be single finite non-negative numbers, ",
         "not all zero.")
  }
  invisible(TRUE)
}

# Log emission densities of a model (g_mseq, or log(f_mseq) if absent)
.log_emissions <- function(par) {
  g <- par$g_mseq
  if (is.null(g)) g <- log(par$f_mseq)
  if (is.null(g) || anyNA(g) || any(g == Inf)) {
    stop("par$g_mseq (or par$f_mseq) is needed, without NA, NaN or +Inf.")
  }
  g
}

# Log posterior marginals log P(X_k = i | Y) (m x n) by a forward-backward pass
# in log space; R counterpart of log_smoothing() in competitors.cpp.
.log_smoothing_R <- function(logPi, qq, g) {
  m <- nrow(g)
  n <- ncol(g)
  lse <- function(v) {
    mx <- max(v)
    if (mx == -Inf) mx else mx + log(sum(exp(v - mx)))
  }
  lse_cols <- function(A) apply(A, 2L, lse)
  la <- lb <- matrix(0, m, n)
  for (k in seq_len(n)) {
    # (la[j, k - 1] + qq[j, i]) summed over j in log space, for each i
    a <- (if (k == 1L) logPi else lse_cols(la[, k - 1L] + qq)) + g[, k]
    c <- lse(a)
    if (c == -Inf) {
      stop("The observations have probability zero under the model ",
           "(from observation ", k, " on).")
    }
    la[, k] <- a - c
  }
  if (n > 1L) {
    for (k in (n - 1L):1L) {
      # qq[i, j] + g[j, k + 1] + lb[j, k + 1] summed over j, for each i
      b <- lse_cols(t(qq) + (g[, k + 1L] + lb[, k + 1L]))
      lb[, k] <- b - max(b)
    }
  }
  lp <- la + lb
  lp - rep(apply(lp, 2L, lse), each = m)
}

#' G-classifier, R version
#'
#' @param par Model parameters
#' @param C1 Constant 1
#' @param C2 Constant 2
#' @param C3 Constant 3
#' @param C4 Constant 4
#'
#' @details
#' The generalized risk-based classifier of Lember and Koloydenko (2014,
#' eq. 18) returns a path \eqn{x} that maximises
#' \deqn{C_1 \sum_k \log P(X_k = x_k \mid Y) + C_2 \log P(X = x, Y)
#'   + C_3 \sum_k \log P(X_k = x_k) + C_4 \log P(X = x),}
#' found by dynamic programming (their recursion 23). The constants must be
#' non-negative and not all zero; a term whose constant is 0 is left out, so
#' zero probabilities in it do not matter. The posterior marginals
#' \eqn{P(X_k = i \mid Y)} (needed when `C1 > 0`) are computed in log space,
#' so they stay accurate when emission densities underflow; the observations
#' must then have positive probability under the model.
#'
#' Special cases depending on the constants:
#' \itemize{
#'   \item C1 = C3 = C4 = 0: Viterbi
#'   \item C2 = C3 = C4 = 0: pointwise MAP
#'   \item C1 = C2 = C3 = 0: maximum prior probability
#'   \item C1 = C2 = C4 = 0: marginal prior mode
#'   \item C1 = C3 = 0: generalized Viterbi
#' }
#'
#' @references Lember, J. and Koloydenko, A. A. (2014). Bridging Viterbi and
#'   posterior decoding: a generalized risk approach to hidden path inference
#'   based on hidden Markov models. *Journal of Machine Learning Research*,
#'   15, 1-58.
#'
#' @return Estimated sequence, its probability and estimation time
#' @export
G_classifier.R <- function(par, C1 = 0, C2 = 1, C3 = 0, C4 = 0) {
  .check_G_constants(C1, C2, C3, C4)
  m <- par$m
  n <- par$n
  Pi <- par$Pi
  logPi <- par$logPi
  pp <- par$pp
  qq <- par$qq
  g <- .log_emissions(par)

  # Start timer
  time <- Sys.time()

  # Per-time scores C1 log P(X_k = j | Y) + C2 log f_j(Y_k) + C3 log P(X_k = j)
  hh <- matrix(0, nrow = m, ncol = n)
  if (C1 > 0) hh <- hh + C1 * .log_smoothing_R(logPi, qq, g)
  if (C2 > 0) hh <- hh + C2 * g
  if (C3 > 0) {
    prob_x <- Pi
    hh[, 1] <- hh[, 1] + C3 * logPi
    for (k in seq_len(n)[-1]) {
      prob_x <- c(t(pp) %*% prob_x)
      hh[, k] <- hh[, k] + C3 * log(prob_x)
    }
  }

  # Dynamic programming with weight C2 + C4 on the log transition probabilities
  C24 <- C2 + C4
  W <- if (C24 > 0) C24 * qq else matrix(0, m, m)
  rho <- hh[, 1] + (if (C24 > 0) C24 * logPi else 0)
  zeta <- matrix(0L, nrow = m, ncol = n)
  rho.new <- rho
  for (k in seq_len(n)[-1]) {
    for (i in seq_len(m)) {
      tmp <- rho + W[, i]
      zeta[i, k - 1] <- which.max(tmp)
      rho.new[i] <- max(tmp) + hh[i, k]
    }
    rho <- rho.new
  }

  # Backtracking
  xx <- rep(0L, n)
  xx[n] <- which.max(rho)
  if (n > 1) {
    for (k in (n - 1):1) {
      xx[k] <- zeta[xx[k + 1], k]
    }
  }

  # Stop timer
  time <- difftime(Sys.time(), time, units = "secs")

  # Compute path probability
  logp <- .path_logp(xx, par)
  return(list(
    xx = xx,
    logp = logp,
    time = time
  ))
}

#' G-classifier, C++ version
#'
#' @param par Model parameters
#' @param C1 Constant 1
#' @param C2 Constant 2
#' @param C3 Constant 3
#' @param C4 Constant 4
#'
#' @inherit G_classifier.R details
#' @inherit G_classifier.R references
#'
#' @return Estimated sequence, its probability and estimation time
#' @export
G_classifier.CPP <- function(par, C1 = 0, C2 = 1, C3 = 0, C4 = 0) {
  .check_G_constants(C1, C2, C3, C4)
  m <- par$m
  n <- par$n
  Pi <- par$Pi
  logPi <- par$logPi
  pp <- par$pp
  qq <- par$qq
  g <- .log_emissions(par)

  # Start timer
  time <- Sys.time()

  # Start estimation
  xx <- c(G_classifier_cpp(C1, C2, C3, C4, n, m, Pi, logPi, pp, qq, g))

  # Stop timer
  time <- difftime(Sys.time(), time, units = "secs")

  # Compute path probability
  logp <- .path_logp(xx, par)
  return(list(
    xx = xx,
    logp = logp,
    time = time
  ))
}

#' PMAP decoder, C++ version
#'
#' @param par Model parameters
#' @param n.rep Number of repetition (for timing)
#'
#' @details
#' Returns, at each time \eqn{k}, a state maximising the posterior
#' probability \eqn{P(X_k = i \mid Y)}. The forward-backward pass starts from
#' the log emission densities, scaled at each time so that the largest
#' density is 1, which keeps it accurate when the densities themselves
#' underflow (an observation far from the mean of every state). Whenever a
#' normaliser of this pass is too small for its result to be trusted, the
#' posterior is computed again in log space. The observations must have
#' positive probability under the model. The reported time is that of the
#' forward-backward pass, without the scaling of the densities.
#'
#' @return Estimated sequence, its probability and estimation time
#' @export
PMAP.CPP <- function(par, n.rep = 1) {
  m <- par$m
  n <- par$n
  g <- .log_emissions(par)

  # Start estimation
  res <- PMAP_timer_cpp(n.rep, n, m, par$Pi, par$logPi, par$pp, par$qq, g)

  # Compute path probability
  logp <- .path_logp(c(res$xx), par)
  return(list(
    xx = c(res$xx),
    logp = logp,
    time = res$time,
    time_ms = res$time_ms
  ))
}

#' K-segmentation, R version
#'
#' @param K_max Maximum number of constant pieces
#' @param par Model parameters
#'
#' @return Estimated sequences, their probabilities and estimation time
#' @export
K_segmentation.R <- function(par, K_max = NULL) {
  # Load some variables
  m <- par$m
  mseq <- par$mseq
  n <- par$n
  if (is.null(K_max)) K_max <- min(10L, n)
  logPi <- par$logPi
  qq <- par$qq
  g_mseq <- par$g_mseq

  # Start timer
  time <- Sys.time()

  # Pre-computing some useful quantities
  Kseq <- 1:K_max

  # Forward pass
  gamma <- array(-Inf, dim = c(m, n, K_max))
  gamma[, 1, 1] <- g_mseq[, 1] + logPi
  delta_x <- array(NA, dim = c(m, n, K_max))
  delta_s <- array(NA, dim = c(m, n, K_max))
  for (k in 2:n) {
    for (i in mseq) {
      for (s in Kseq) {
        curr.max <- -Inf
        i.max <- i  # valid placeholders if every candidate is -Inf
        s.max <- s
        tmp <- -Inf
        for (j in mseq) {
          t <- ifelse(j == i, s, s - 1)
          tmp <- ifelse(t >= 1, gamma[j, k - 1, t] + qq[j, i], -Inf)
          if (tmp > curr.max) {
            curr.max <- tmp
            i.max <- j
            s.max <- t
          }
        }
        gamma[i, k, s] <- curr.max + g_mseq[i, k]
        delta_x[i, k, s] <- i.max
        delta_s[i, k, s] <- s.max
      }
    }
  }

  # Backward pass
  xx <- matrix(NA, nrow = K_max, ncol = n)
  ss <- matrix(NA, nrow = K_max, ncol = n)
  for (K in Kseq) {
    xx[K, n] <- which.max(gamma[, n, K])
    ss[K, n] <- K
  }
  for (k in (n - 1):1) {
    for (K in Kseq) {
      xx[K, k] <- delta_x[xx[K, k + 1], k + 1, ss[K, k + 1]]
      ss[K, k] <- delta_s[xx[K, k + 1], k + 1, ss[K, k + 1]]
    }
  }

  # Stop timer
  time <- difftime(Sys.time(), time, units = "secs")

  # Check that all went well
  if (any(Kseq !=
          apply(xx, 1, function(ww) sum(ww[2:n] != ww[1:(n - 1)]) + 1))) {
    cat("Problem in K-segmentation.")
  }

  # Compute path probability
  logp <- rep(0, K_max)
  for (K in Kseq) {
    logp[K] <- .path_logp(xx[K, ], par)
  }
  return(list(
    xx = xx,
    logp = logp,
    time = time
  ))
}

#' K-segmentation, C++ version
#'
#' @param K_max Maximum number of constant pieces
#' @param par Model parameters
#'
#' @return Estimated sequences, their probabilities and estimation time
#' @export
K_segmentation.CPP <- function(par, K_max = NULL) {
  # Load some variables
  m <- par$m
  n <- par$n
  if (is.null(K_max)) K_max <- min(10L, n)
  logPi <- par$logPi
  qq <- par$qq
  g_mseq <- par$g_mseq
  Kseq <- 1:K_max

  # Start timer
  time <- Sys.time()

  # Start estimation
  xx <- K_segmentation_cpp(K_max, n, m, logPi, qq, g_mseq)

  # Stop timer
  time <- difftime(Sys.time(), time, units = "secs")

  # Check that all went well
  if (any(Kseq !=
          apply(xx, 1, function(ww) sum(ww[2:n] != ww[1:(n - 1)]) + 1))) {
    cat("Problem in K-segmentation.\n")
  }

  # Compute path probability
  logp <- rep(0, K_max)
  for (K in Kseq) {
    logp[K] <- .path_logp(xx[K, ], par)
  }
  return(list(
    xx = xx,
    logp = logp,
    time = time
  ))
}
