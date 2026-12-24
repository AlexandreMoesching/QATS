# PMAP and the G-classifier on data where emission densities underflow, with
# zero probabilities, and with observations of probability zero. Checked
# against a brute force over all paths of small models.

# Small test models
gauss_par <- function(yy, mu, sigma, Pi, pp) {
  g <- t(sapply(seq_along(mu), function(i) dnorm(yy, mu[i], sigma, log = TRUE)))
  hmm_par(Pi, pp, g, yy)
}
model_outliers <- function() {
  # m = 2, sigma = 0.1: exp(log density) is 0 for both states at y = 30, -25
  yy <- c(1.1, -25, 0.9, 2.05, 30, 1.95, 2.1, 1.0, 0.95)
  gauss_par(yy, c(1, 2), 0.1, c(0.6, 0.4), matrix(c(0.9, 0.2, 0.1, 0.8), 2))
}
model_zeros <- function() {
  # m = 3, no jumps between states 1 and 3, state 3 impossible at time 1,
  # state 2 impossible at time 6, and an outlier at time 4
  yy <- c(1.0, 1.1, 2.2, 40, 2.9, 3.1, 2.0)
  pp <- matrix(c(0.8, 0.1, 0, 0.2, 0.8, 0.3, 0, 0.1, 0.7), 3)
  par <- gauss_par(yy, 1:3, 0.2, c(0.5, 0.5, 0), pp)
  par$g_mseq[2, 6] <- -Inf
  par$GG <- t(apply(par$g_mseq, 1, cumsum))
  par
}
model_tiny_jumps <- function() {
  # Jump probability 1e-300; state 2 is e^2000 less likely than state 1 at
  # every time but the fourth, where it is e^1000 more likely. Staying in
  # state 1 (log-likelihood -1000) beats two jumps (-1382), so the posterior
  # mode is state 1 at every time. The scaled pass meets a normaliser of
  # 1e-300 at time 4 and hands over to the log-space pass.
  g <- rbind(c(0, 0, 0, -1000, 0, 0, 0, 0), rep(-2000, 8))
  g[2, 4] <- 0
  hmm_par(c(0.5, 0.5), matrix(c(1 - 1e-300, 1e-300, 1e-300, 1 - 1e-300), 2), g)
}

pmap_brute <- function(bf) {
  mode <- apply(bf$lpost, 2, which.max)
  srt  <- apply(bf$lpost, 2, sort, decreasing = TRUE)
  list(mode = mode, clear = srt[1, ] - srt[2, ] > 1e-8)
}

test_that("PMAP and G(C1 = 1) give the posterior mode when densities underflow", {
  for (par in list(model_outliers(), model_zeros(), model_tiny_jumps())) {
    bf  <- brute_force_paths(par)
    ref <- pmap_brute(bf)
    expect_gt(sum(ref$clear), par$n - 2)
    for (xx in list(PMAP.CPP(par)$xx,
                    G_classifier.CPP(par, C1 = 1, C2 = 0)$xx,
                    G_classifier.R(par,   C1 = 1, C2 = 0)$xx)) {
      expect_equal(c(xx)[ref$clear], ref$mode[ref$clear])
    }
  }
  # The scaled pass alone would return state 2 at time 4 here
  expect_equal(c(PMAP.CPP(model_tiny_jumps())$xx), rep(1, 8))
})

test_that("the G-classifier maximises the generalized risk objective", {
  Cs <- list(c(1, 0, 0, 0), c(0, 1, 0, 0), c(1, 1, 0, 0), c(1e-3, 0, 1, 0),
             c(0, 0, 0, 1), c(0, 0, 1, 0), c(0.5, 1, 0.3, 0.2),
             c(1, 0, 0, 1e-3), c(2, 0.01, 0, 0))
  for (par in list(model_outliers(), model_zeros(), model_tiny_jumps())) {
    bf <- brute_force_paths(par)
    for (C in Cs) {
      best <- max(G_objective(bf, C))
      tol  <- 1e-9 * (1 + abs(best))
      for (xx in list(G_classifier.CPP(par, C[1], C[2], C[3], C[4])$xx,
                      G_classifier.R(par,   C[1], C[2], C[3], C[4])$xx)) {
        val <- G_objective(bf, C, matrix(as.integer(xx), 1))
        expect_true(is.finite(val) || !is.finite(best),
                    label = paste("finite objective for C =", toString(C)))
        expect_gte(val, best - tol)
      }
    }
  }
})

test_that("PMAP agrees with a log-space reference on regular data", {
  set.seed(21)
  for (m in c(2, 5)) {
    par <- sample.HMM(n = 3000, m = m, K = 20,
                      emi.param = list(mu = seq_len(m), sigma = rep(1, m)))
    post <- posterior_reference(par)
    srt  <- apply(post, 2, sort, decreasing = TRUE)
    ok   <- srt[1, ] - srt[2, ] > 1e-8
    expect_equal(c(PMAP.CPP(par)$xx)[ok], apply(post, 2, which.max)[ok])
  }
})

test_that("C++ and R G-classifiers return the same path", {
  set.seed(22)
  par <- sample.HMM(n = 400, m = 3, K = 10,
                    emi.param = list(mu = 1:3, sigma = rep(0.6, 3)))
  for (C in list(c(1, 0, 0, 0), c(0, 1, 0, 1), c(1, 0.5, 0.2, 0), c(0, 0, 1, 0))) {
    expect_equal(c(G_classifier.CPP(par, C[1], C[2], C[3], C[4])$xx),
                 c(G_classifier.R(par,   C[1], C[2], C[3], C[4])$xx))
  }
})

test_that("observations of probability zero give an error", {
  # Every density is zero at time 3
  g <- matrix(log(0.5), 2, 6); g[, 3] <- -Inf
  par <- hmm_par(c(0.5, 0.5), matrix(c(0.9, 0.1, 0.1, 0.9), 2), g)
  expect_error(PMAP.CPP(par), "probability zero.*observation 3")
  expect_error(G_classifier.CPP(par, C1 = 1, C2 = 0), "probability zero")
  expect_error(G_classifier.R(par,   C1 = 1, C2 = 0), "probability zero")
  # Without the posterior term the dynamic programme still runs
  expect_length(G_classifier.CPP(par)$xx, 6)
  # The chain cannot leave state 1, which is impossible at time 4
  g <- matrix(0, 2, 6); g[1, 4] <- -Inf
  par <- hmm_par(c(1, 0), diag(2), g)
  expect_error(PMAP.CPP(par), "probability zero.*observation 4")
})

test_that("the constants of the G-classifier are checked", {
  par <- model_outliers()
  expect_error(G_classifier.CPP(par, -1, 1), "non-negative")
  expect_error(G_classifier.CPP(par, 0, 0, 0, 0), "not all zero")
  expect_error(G_classifier.R(par, NA, 1), "non-negative")
})
