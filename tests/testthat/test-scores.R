# Brute-force checks of the maximisation over the states for 2- and
# 3-segment paths, in R (argH2, argH3) and in C++ (H2_vec_cpp, H3_mat_cpp).
# argH3 uses direct enumeration for m <= 3 and the O(m^2) chain otherwise,
# so m = 2, ..., 5 covers both code paths. As in the paper, neighbouring
# segments have different states (i1 != i2, i2 != i3; i1 = i3 is allowed).

rand_par <- function(n, m, seed, zero_q = FALSE) {
  set.seed(seed)
  g  <- matrix(stats::rnorm(m * n, sd = 2), m, n)
  pp <- matrix(stats::runif(m * m), m, m)
  if (zero_q) {
    off <- which(row(pp) != col(pp))
    pp[sample(off, min(length(off), m))] <- 0
  }
  pp <- pp / rowSums(pp)
  Pi <- stats::runif(m)
  QATS:::.prepare_model(hmm_par(Pi / sum(Pi), pp, g))
}

brute_h2 <- function(l, k, r, x0, par) {
  best <- -Inf
  for (i1 in seq_len(par$m)) for (i2 in seq_len(par$m)[-i1]) {
    best <- max(best, QATS:::.logp(QATS:::G2(l, k, r, x0, i1, i2, par)))
  }
  best
}

brute_h3 <- function(l, k1, k2, r, x0, par) {
  best <- -Inf
  for (i1 in seq_len(par$m)) for (i2 in seq_len(par$m)[-i1]) {
    for (i3 in seq_len(par$m)[-i2]) {
      best <- max(best, QATS:::.logp(
        QATS:::G3(l, k1, k2, r, x0, i1, i2, i3, par)))
    }
  }
  best
}

for (m in 2:5) for (zero_q in c(FALSE, TRUE)) {
  test_that(sprintf("H2 and H3 equal the brute-force maxima (m = %d%s)", m,
                    if (zero_q) ", zero transitions" else ""), {
    par <- rand_par(n = 14, m = m, seed = 10 * m + zero_q, zero_q = zero_q)
    for (w in list(c(1, 9, 1), c(5, 12, 2))) {
      l <- w[1]; r <- w[2]; x0 <- w[3]
      h2c <- QATS:::H2_vec_cpp(l - 1, r - 1, x0 - 1, par$m, par$logPi, par$qq,
                        par$GG, par$ZZ)
      h3c <- QATS:::H3_mat_cpp(l - 1, r - 1, x0 - 1, par$m, par$logPi, par$qq,
                        par$GG, par$ZZ)
      for (k in (l + 1):r) {
        ref <- brute_h2(l, k, r, x0, par)
        a   <- argH2(l, k, r, x0, par)
        expect_equal(a$h_star, ref, tolerance = 1e-10)
        expect_equal(h2c[k - l + 1], ref, tolerance = 1e-10)
        expect_equal(QATS:::.logp(QATS:::G2(l, k, r, x0, a$i_star[1],
                                            a$i_star[2], par)), ref,
                     tolerance = 1e-10)
      }
      for (k1 in (l + 1):(r - 1)) for (k2 in (k1 + 1):r) {
        ref <- brute_h3(l, k1, k2, r, x0, par)
        a   <- argH3(l, k1, k2, r, x0, par)
        expect_equal(a$h_star, ref, tolerance = 1e-10)
        expect_equal(h3c[k1 - l + 1, k2 - l + 1], ref, tolerance = 1e-10)
        i <- a$i_star
        expect_equal(QATS:::.logp(QATS:::G3(l, k1, k2, r, x0, i[1], i[2],
                                            i[3], par)), ref,
                     tolerance = 1e-10)
      }
    }
  })
}

test_that("H3 with zero emission densities equals the brute-force maximum", {
  set.seed(3)
  m  <- 4
  g  <- matrix(stats::rnorm(m * 12), m, 12)
  g[sample(length(g), 12)] <- -Inf
  pp <- matrix(1 / m, m, m)
  par <- QATS:::.prepare_model(hmm_par(rep(1 / m, m), pp, g))
  expect_false(is.null(par$ZZ))
  h3c <- QATS:::H3_mat_cpp(0, 11, 0, m, par$logPi, par$qq, par$GG, par$ZZ)
  for (k1 in 2:11) for (k2 in (k1 + 1):12) {
    ref <- brute_h3(1, k1, k2, 12, 1, par)
    expect_equal(argH3(1, k1, k2, 12, 1, par)$h_star, ref, tolerance = 1e-10)
    expect_equal(h3c[k1, k2], ref, tolerance = 1e-10)
  }
})
