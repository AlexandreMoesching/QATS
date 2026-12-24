sim_model <- function(n = 2000, m = 3, sigma = 0.5, K = 5, seed = 1) {
  set.seed(seed)
  sample.HMM(n = n, m = m, K = K,
             emi.param = list(mu = seq_len(m), sigma = rep(sigma, m)))
}

test_that("qats() agrees with QATS.CPP() and with the R engine", {
  for (s in 1:5) {
    par <- sim_model(m = 2 + s %% 3, seed = s)
    fit <- qats(par)
    old <- QATS.CPP(par)
    ref <- qats(par, engine = "R")
    expect_s3_class(fit, "qats")
    expect_identical(fit$path, as.integer(old$xx))
    expect_equal(fit$logp, old$logp, tolerance = 1e-9)
    expect_identical(fit$segments, ref$segments)
    expect_equal(fit$logp, ref$logp, tolerance = 1e-9)
  }
})

test_that("segments, path and logp are consistent", {
  par <- sim_model(n = 5000, m = 4, seed = 7)
  fit <- qats(par)
  seg <- fit$segments
  expect_identical(seg$start[1], 1L)
  expect_identical(seg$end[nrow(seg)], as.integer(par$n))
  expect_identical(seg$start[-1], seg$end[-nrow(seg)] + 1L)
  expect_true(all(diff(seg$state) != 0))
  expect_identical(rep(seg$state, seg$end - seg$start + 1L), fit$path)
  expect_equal(fit$logp, QATS:::.path_logp(fit$path, par), tolerance = 1e-9)
  expect_identical(fit$n_zero, 0L)
  expect_true(fit$n_windows >= nrow(seg))
})

test_that("path = FALSE keeps only the segments", {
  par <- sim_model(seed = 3)
  a <- qats(par)
  b <- qats(par, path = FALSE)
  expect_null(b$path)
  expect_identical(a$segments, b$segments)
  expect_identical(as.integer(b), a$path)
})

test_that("options are passed through", {
  par <- sim_model(n = 3000, m = 3, sigma = 1, K = 20, seed = 11)
  for (opt in list(list(d0 = 5L), list(n.seeds = 1L), list(rotate = TRUE))) {
    fit <- do.call(qats, c(list(par), opt))
    old <- QATS.CPP(par, opt)
    expect_identical(fit$path, as.integer(old$xx))
  }
})

test_that("an initial partition gives the same result as QATS.CPP", {
  par  <- sim_model(n = 1000, seed = 5)
  init <- c(1L, 200L, 650L)
  SS   <- cbind(init, c(init[-1] - 1L, par$n))
  fit  <- qats(par, init = init)
  expect_identical(fit$path, as.integer(QATS.CPP(par, list(SS = SS))$xx))
  expect_identical(fit$segments, qats(par, init = init, engine = "R")$segments)
  expect_error(qats(par, init = c(2, 10)), "init")
  expect_error(qats(par, init = c(1, 10, 5)), "init")
  expect_error(qats(par, init = c(1, par$n + 1)), "init")
})

test_that("hmm_par() builds a model from log densities", {
  set.seed(2)
  xx <- rep(1:3, c(300, 400, 300))
  yy <- rpois(length(xx), c(1, 5, 10)[xx])
  g  <- t(sapply(c(1, 5, 10), function(l) dpois(yy, l, log = TRUE)))
  pp <- matrix(0.001, 3, 3); diag(pp) <- 0.998
  par <- hmm_par(rep(1, 3) / 3, pp, g, yy)
  fit <- qats(par)
  expect_lte(mean(fit$path != xx), 0.05)
  expect_lte(fit$logp, Viterbi.CPP(par)$logp + 1e-8)
  expect_error(hmm_par(c(0.5, 0.6), diag(2), matrix(0, 2, 5)), "probability")
  expect_error(hmm_par(c(0.5, 0.5), diag(2), matrix(0, 3, 5)), "m x m")
})

test_that("hmm_par() handles zero densities", {
  set.seed(4)
  xx <- rep(1:2, c(50, 50))
  yy <- runif(100, xx - 1, xx)  # supports [0, 1] and [1, 2]
  g  <- rbind(dunif(yy, 0, 1.2, log = TRUE), dunif(yy, 0.8, 2, log = TRUE))
  pp <- matrix(c(0.99, 0.01, 0.01, 0.99), 2)
  fit <- qats(hmm_par(c(0.5, 0.5), pp, g, yy))
  expect_identical(fit$n_zero, 0L)
  expect_true(is.finite(fit$logp))
  expect_identical(fit$segments,
                   qats(hmm_par(c(0.5, 0.5), pp, g), engine = "R")$segments)
})

test_that("print, summary and plot methods work", {
  par <- sim_model(seed = 9)
  fit <- qats(par)
  expect_output(print(fit), "QATS decoding")
  s <- summary(fit)
  expect_s3_class(s, "summary.qats")
  expect_equal(sum(s$occupancy), 1)
  expect_output(print(s), "Segment lengths")
  pdf(NULL)
  on.exit(grDevices::dev.off())
  expect_invisible(plot(fit))
  expect_invisible(plot(fit, par))
})

test_that("pairwise search and grid check agree between the C++ and R engines", {
  for (s in 1:4) {
    par <- sim_model(n = 1500, m = 2 + s %% 3, sigma = 0.4, K = 15,
                     seed = 100 + s)
    for (opt in list(list(pairwise = TRUE), list(check = 32L),
                     list(pairwise = TRUE, check = 64L))) {
      a <- do.call(qats, c(list(par), opt))
      b <- do.call(qats, c(list(par, engine = "R"), opt))
      expect_identical(a$segments, b$segments)
      expect_equal(a$logp, b$logp, tolerance = 1e-9)
      expect_identical(a$path, as.integer(QATS.CPP(par, opt)$xx))
    }
  }
})

test_that("the grid check recovers segments that the search misses", {
  # Nearly noiseless data, where every missed segment costs much likelihood
  short <- function(opt) {
    vapply(1:10, function(s) {
      par <- sim_model(n = 20001, m = 2, sigma = 0.1, K = 40, seed = 500 + s)
      Viterbi.CPP(par)$logp - do.call(qats, c(list(par), opt))$logp
    }, numeric(1))
  }
  article <- short(list(check = 0L))
  for (opt in list(list(check = 64L), list())) {   # list(): the default, 256
    s <- short(opt)
    expect_true(all(s >= -1e-6))
    expect_lt(sum(s), sum(article) / 4)
  }
})

test_that("the default check is 256 in every interface", {
  par <- sim_model(n = 5001, m = 3, sigma = 0.3, K = 20, seed = 77)
  fit <- qats(par)
  expect_identical(fit$segments, qats(par, check = 256L)$segments)
  expect_identical(as.integer(fit), as.integer(QATS.CPP(par)$xx))
  expect_identical(as.integer(fit), as.integer(QATS.R(par)$xx))
  expect_identical(as.integer(fit), as.integer(qats(par, engine = "R")))
  expect_equal(formals(qats)$check, 256L)
})

test_that("check and pairwise are validated", {
  par <- sim_model(n = 200, seed = 1)
  expect_error(qats(par, check = -1))
  expect_error(qats(par, check = 1.5))
  expect_error(qats(par, pairwise = NA))
})
