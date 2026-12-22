# Zero probabilities (review 2.1) and input validation.

# HMM with uniform emissions on overlapping intervals: f_i = U(i - 1, i + 1),
# so that f_i(y) = 0 for observations outside state i's support.
par_uniform <- function(n, m, stay, seed) {
  set.seed(seed)
  pp <- matrix((1 - stay) / (m - 1), m, m)
  diag(pp) <- stay
  xx <- integer(n)
  xx[1] <- sample(m, 1)
  for (k in 2:n) xx[k] <- sample(m, 1, prob = pp[xx[k - 1], ])
  yy <- stats::runif(n, xx - 1, xx + 1)
  f  <- t(vapply(seq_len(m), function(i) stats::dunif(yy, i - 1, i + 1), numeric(n)))
  g  <- log(f)
  list(n = n, m = m, mseq = seq_len(m), Pi = rep(1 / m, m), logPi = rep(-log(m), m),
       pp = pp, qq = log(pp), f_mseq = f, g_mseq = g,
       GG = t(apply(g, 1, cumsum)), xx = xx, yy = yy)
}

test_that("zero emission densities: no crash, admissible path, R and C++ agree", {
  for (seed in 1:20) {
    par <- par_uniform(n = 400, m = 3, stay = 0.95, seed = seed)
    expect_true(any(par$GG == -Inf))
    r_cpp <- QATS.CPP(par)
    r_R   <- QATS.R(par)
    expect_identical(as.integer(r_cpp$xx), as.integer(r_R$xx))
    expect_true(is.finite(r_cpp$logp))
    expect_equal(r_cpp$logp, r_R$logp, tolerance = 1e-10)
    # every observation lies in the support of its decoded state
    expect_true(all(par$f_mseq[cbind(r_cpp$xx, seq_len(par$n))] > 0))
    expect_true(is.finite(Viterbi.CPP(par)$logp))
    expect_lte(r_cpp$logp, Viterbi.CPP(par)$logp + 1e-8)
  }
})

test_that("zero self-transition: one-step visits can be decoded", {
  # State 3 is visited for exactly one step at a time (p_33 = 0).
  pp <- matrix(c(0.97, 0.02, 0.5,
                 0.02, 0.97, 0.5,
                 0.01, 0.01, 0), 3, 3)
  set.seed(6)
  par <- sample.HMM(n = 3000, m = 3, pp = pp, Pi = c(0.5, 0.5, 0),
                    emi.param = list(mu = c(0, 2, 8), sigma = rep(0.5, 3)))
  expect_true(any(par$xx == 3))
  r_cpp <- QATS.CPP(par)
  r_R   <- QATS.R(par)
  vit   <- Viterbi.CPP(par)
  expect_true(is.finite(r_cpp$logp))
  expect_true(is.finite(vit$logp))
  expect_identical(as.integer(r_cpp$xx), as.integer(r_R$xx))
  # Single-step visits are spikes along the diagonal k2 = k1 + 1, which the
  # optimistic search cannot always find (they have no slope to follow).
  # Every decoded visit must be a true one, and most must be found (before
  # the fix, p_33 = 0 produced NaN scores and no visit could be decoded).
  found <- which(r_cpp$xx == 3)
  expect_true(all(found %in% which(par$xx == 3)))
  expect_gt(length(found), 0.5 * sum(par$xx == 3))
  # no transition with zero probability
  n <- par$n
  expect_true(all(pp[cbind(r_cpp$xx[-n], r_cpp$xx[-1])] > 0))
})

test_that("zero off-diagonal transitions are never used", {
  # Cyclic chain 1 -> 2 -> 3 -> 1; the reverse jumps are impossible.
  pp <- matrix(c(0.98, 0, 0.02,
                 0.02, 0.98, 0,
                 0, 0.02, 0.98), 3, 3)
  for (seed in 1:10) {
    set.seed(seed)
    par <- sample.HMM(n = 2000, m = 3, pp = pp, Pi = c(1, 0, 0),
                      emi.param = list(mu = 1:3, sigma = rep(0.6, 3)))
    xx  <- QATS.CPP(par)$xx
    n   <- par$n
    expect_true(all(pp[cbind(xx[-n], xx[-1])] > 0))
    expect_equal(xx[1], 1)
    expect_true(is.finite(QATS.CPP(par)$logp))
  }
})

test_that("path log-probabilities agree with a direct sum", {
  par <- par_uniform(n = 300, m = 3, stay = 0.9, seed = 2)
  xx  <- Viterbi.CPP(par)$xx
  direct <- par$logPi[xx[1]] + sum(par$qq[cbind(xx[-par$n], xx[-1])]) +
    sum(par$g_mseq[cbind(xx, seq_len(par$n))])
  expect_equal(QATS:::.path_logp(xx, par), direct, tolerance = 1e-10)
  expect_equal(QATS:::G0(xx, par), direct, tolerance = 1e-10)
  expect_equal(QATS:::.path_logp(QATS.CPP(par)$xx, par), QATS.CPP(par)$logp,
               tolerance = 1e-10)
})

test_that("invalid models are rejected with a clear error", {
  par <- sample.HMM(n = 50, m = 2, K = 3)
  # GG holds cumulative sums, so a NaN log-density shows in its last column
  g <- par$g_mseq; g[1, 10] <- NaN
  bad <- par; bad$GG <- t(apply(g, 1, cumsum))
  expect_error(QATS.CPP(bad), "GG")
  bad <- par; bad$GG[2, 50] <- Inf
  expect_error(QATS.CPP(bad), "GG")
  bad <- par; bad$qq[1, 2] <- NA
  expect_error(QATS.CPP(bad), "qq")
  bad <- par; bad$logPi <- c(-Inf, -Inf)
  expect_error(QATS.CPP(bad), "logPi")
  bad <- par; bad$GG <- bad$GG[, -1]
  expect_error(QATS.CPP(bad))
  bad <- par; bad$GG[1, ] <- -Inf; bad$g_mseq <- NULL; bad$f_mseq <- NULL
  expect_error(QATS.CPP(bad), "g_mseq")
})
