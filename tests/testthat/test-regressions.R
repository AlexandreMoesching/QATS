# Regression tests for the bugs found in the review of commit 4b3bb60.

# ── lp_norm (review 2.3) ──────────────────────────────────────────────────────

test_that("lp_norm(p = 2) is the root mean squared error", {
  x0 <- rep(1, 1000)
  x1 <- c(rep(1, 900), rep(2, 100))
  expect_equal(lp_norm(x0, x1, 2), sqrt(0.1))
  expect_equal(lp_norm(x0, x1, 1), 0.1)
  set.seed(3)
  a <- sample(1:5, 200, TRUE); b <- sample(1:5, 200, TRUE)
  expect_equal(lp_norm(a, b, 2), sqrt(mean((a - b)^2)))
  expect_equal(lp_norm(a, b, 3), mean(abs(a - b)^3)^(1 / 3))
})

test_that("C++ lp-norms agree with the definition (m = 2: l1 = l0, l2 = sqrt(l0))", {
  set.seed(5)
  m  <- 2
  pp <- matrix(c(0.99, 0.01, 0.01, 0.99), 2)
  res <- QATS_vs_Viterbi_norm(1000L, m, c(0.5, 0.5), pp, c(1, 2), c(0.7, 0.7),
                              3L, 3L, FALSE, 1L, 5L)
  for (r in list(res$res_Vit, res$res_QATS)) {
    expect_equal(r[, 3], r[, 2])
    expect_equal(r[, 4], sqrt(r[, 2]))
  }
})

# ── G-classifier (review 2.4) ─────────────────────────────────────────────────

test_that("G-classifier with C1 = 1 equals posterior (PMAP) decoding", {
  set.seed(11)
  par <- sample.HMM(n = 600, m = 3, K = 30,
                    emi.param = list(mu = 1:3, sigma = rep(0.8, 3)))
  post <- posterior_reference(par)
  ref  <- apply(post, 2, which.max)
  # Only compare where the posterior maximum is clear (no numerical ties)
  srt  <- apply(post, 2, sort, decreasing = TRUE)
  ok   <- srt[1, ] - srt[2, ] > 1e-8
  expect_gt(sum(ok), 500)
  expect_equal(c(G_classifier.CPP(par, C1 = 1, C2 = 0)$xx)[ok], ref[ok])
  expect_equal(c(G_classifier.R(par,   C1 = 1, C2 = 0)$xx)[ok], ref[ok])
  expect_equal(c(PMAP.CPP(par)$xx)[ok], ref[ok])
})

# ── Optimistic search with ties (review 5.1) ──────────────────────────────────

test_that("OS returns a local maximum on the plateau example", {
  v <- c(NA, 5, 3, 3, 3, 3, 3, 3, 3, 3)
  res <- QATS:::OS(2L, 10L, 3L, function(k) v[k],
                   function(k) list(h_star = v[k], i_star = 1L))
  expect_true(is_local_max(v, res$k_star, 2:10))
})

test_that("OS returns a local maximum for integer-valued functions with ties", {
  set.seed(1)
  for (rep in 1:2000) {
    n <- sample(5:120, 1)
    v <- c(NA, cumsum(sample(-1:1, n - 1, TRUE)))
    res <- QATS:::OS(2L, n, 3L, function(k) v[k],
                     function(k) list(h_star = v[k], i_star = 1L))
    expect_true(is_local_max(v, res$k_star, 2:n))
  }
})

test_that("QATS.R and QATS.CPP break ties in the same way", {
  # Dyadic scores are exact in floating point, so R and C++ see exactly the
  # same ties and must resolve them identically.
  set.seed(2)
  for (rep in 1:500) {
    n  <- sample(6:150, 1)
    par <- par_dyadic(rand_signal(n, sample(1:min(8, n), 1)))
    expect_identical(as.integer(QATS.R(par)$xx), as.integer(QATS.CPP(par)$xx))
  }
})

test_that("QATS.R and QATS.CPP agree when scores tie up to rounding", {
  # Lattice-valued scores computed in floating point: R and C++ round
  # differently, and the comparison tolerance makes them agree anyway.
  set.seed(2)
  for (rep in 1:300) {
    n  <- sample(6:150, 1)
    par <- par_assumption1(rand_signal(n, sample(1:min(8, n), 1)))
    expect_identical(as.integer(QATS.R(par)$xx), as.integer(QATS.CPP(par)$xx))
  }
})

test_that("QATS.R and QATS.CPP agree on noisy data", {
  for (seed in 1:30) {
    set.seed(seed)
    m <- 2 + seed %% 4
    par <- sample.HMM(n = 400, m = m, K = 8,
                      emi.param = list(mu = 1:m, sigma = rep(0.4 + 0.1 * (seed %% 7), m)))
    a <- QATS.R(par); b <- QATS.CPP(par)
    expect_identical(as.integer(a$xx), as.integer(b$xx))
    expect_equal(a$logp, b$logp, tolerance = 1e-10)
  }
})

test_that("the grid check breaks exact ties between rises as C++ does", {
  # Two discrete emission values make the pair walk take few distinct steps,
  # so two rises of the grid check tie exactly in window 25:40. Before the
  # fix, R kept the first rise and C++ a later one. The values are given to
  # 17 digits so that the tie is exact (found by a random search).
  y  <- as.integer(strsplit("1121212112112221212211112112212222122211", "")[[1]])
  le <- matrix(c(-0.93000170755151756, -0.092417512969836899,
                 -0.50178831132227653, -2.4272916909364839), 2)[, y]
  par <- list(n = 40L, m = 2L,
              logPi = c(-2.8974113099632075, -0.056745861747773331),
              qq = matrix(c(-0.28738926264859266, -0.69380519106715643,
                            -1.3871733053066762, -0.6924896027458608), 2),
              g_mseq = le, GG = t(apply(le, 1, cumsum)))
  for (ck in c(8L, 256L)) {
    a <- qats(par, check = ck, engine = "cpp")
    b <- qats(par, check = ck, engine = "R")
    expect_identical(a$path, b$path)
    expect_equal(a$logp, b$logp, tolerance = 1e-10)
  }
})

# ── Timing loop (review 2.2) ──────────────────────────────────────────────────

test_that("repeated timing runs restart from the initial partition", {
  skip_on_cran()
  set.seed(4)
  par <- sample.HMM(n = 20000, m = 3, K = 40,
                    emi.param = list(mu = 1:3, sigma = rep(0.5, 3)))
  invisible(QATS.CPP(par, list(n.rep = 20)))  # warm-up
  single <- median(replicate(41, QATS.CPP(par)$time))
  reps   <- median(replicate(5, QATS.CPP(par, list(n.rep = 40))$time))
  # Before the fix, repetitions after the first only confirmed the final
  # partition and took 30-40% less time than a full run.
  expect_gt(reps / single, 0.85)
})

# ── Initial partitions (review 2.5) ───────────────────────────────────────────

test_that("invalid initial partitions are rejected", {
  par <- sample.HMM(n = 50, m = 2, K = 3)
  bad <- list(
    gap      = rbind(c(1, 10), c(12, 50)),
    overlap  = rbind(c(1, 10), c(10, 50)),
    short    = rbind(c(1, 10), c(11, 49)),
    no_start = rbind(c(2, 10), c(11, 50)),
    reversed = rbind(c(1, 30), c(31, 20), c(21, 50)),
    nonint   = rbind(c(1, 10.5), c(11.5, 50))
  )
  for (SS in bad) {
    expect_error(QATS.R(par,   list(SS = SS)), "opts\\$SS")
    expect_error(QATS.CPP(par, list(SS = SS)), "opts\\$SS")
  }
})

test_that("a valid initial partition gives the same path in R and C++", {
  set.seed(8)
  par <- sample.HMM(n = 300, m = 3, K = 10,
                    emi.param = list(mu = 1:3, sigma = rep(0.6, 3)))
  SS  <- rbind(c(1, 100), c(101, 101), c(102, 300))
  expect_identical(as.integer(QATS.R(par, list(SS = SS))$xx),
                   as.integer(QATS.CPP(par, list(SS = SS))$xx))
})

# ── K-segmentation placeholders (review 2.5) ──────────────────────────────────

test_that("K-segmentation returns valid states when some K is unreachable", {
  set.seed(9)
  # State 2 is absorbing, so at most one change point is possible.
  pp  <- matrix(c(0.9, 0, 0.1, 1), 2)
  par <- sample.HMM(n = 40, m = 2, pp = pp, Pi = c(0.5, 0.5))
  for (res in list(K_segmentation.CPP(par, K_max = 4),
                   K_segmentation.R(par,   K_max = 4))) {
    expect_false(anyNA(res$xx))
    expect_true(all(res$xx %in% 1:2))
  }
})
