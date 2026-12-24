# Reference implementation of the scores in R. It mirrors the C++ core
# (src/qats_core.h): the same formulas, the same comparison rule and the same
# order of candidates, so that R and C++ resolve ties identically. Indices are
# 1-based: a window is l:r with the state x0 of observation l - 1.

# ── Model preparation ─────────────────────────────────────────────────────────

#' Check a model and prepare it for decoding
#'
#' Checks dimensions and values in O(m^2) operations, without reading all of
#' `GG`: since `GG` holds cumulative sums, a `NaN` or infinite value anywhere
#' shows in its last column. If emission densities vanish at some
#' observations (`GG` contains `-Inf`), the cumulative sums of the finite
#' terms and the counts of zero densities (`GG`, `ZZ`) are rebuilt from
#' `g_mseq` (or `f_mseq`), which takes O(mn) operations.
#'
#' @param par Model parameters
#' @return `par`, with `ZZ` added if needed
#' @keywords internal
.prepare_model <- function(par) {
  .validate_par(par)
  m <- par$m
  n <- par$n
  if (anyNA(par$logPi) || any(par$logPi == Inf)) {
    stop("par$logPi must not contain NA, NaN or +Inf.")
  }
  if (anyNA(par$qq) || any(par$qq == Inf)) {
    stop("par$qq must not contain NA, NaN or +Inf.")
  }
  if (all(par$logPi == -Inf)) stop("par$logPi must have a finite entry.")
  last <- par$GG[, n]
  if (anyNA(last) || any(last == Inf)) {
    stop("par$GG must not contain NA, NaN or +Inf.")
  }
  if (any(last == -Inf)) {
    if (!is.null(par$ZZ)) stop("par$GG must be finite when par$ZZ is given.")
    g <- par$g_mseq
    if (is.null(g) && !is.null(par$f_mseq)) g <- log(par$f_mseq)
    if (is.null(g)) {
      stop("par$GG contains -Inf (zero emission densities): ",
           "par$g_mseq or par$f_mseq is needed to handle them.")
    }
    zero_counts <- .cumulative_zero_sums(g)
    par$GG <- zero_counts$GG
    par$ZZ <- zero_counts$ZZ
  }
  if (!is.null(par$ZZ)) {
    stopifnot(is.matrix(par$ZZ), all(dim(par$ZZ) == c(m, n)))
    storage.mode(par$ZZ) <- "integer"
  }
  par
}

#' Cumulative sums of log-densities with zero densities counted separately
#'
#' @param g m x n matrix of log-emission densities, possibly with `-Inf`
#' @return A list with `GG` (row-wise cumulative sums of the finite entries)
#'   and `ZZ` (row-wise cumulative counts of the `-Inf` entries)
#' @keywords internal
.cumulative_zero_sums <- function(g) {
  if (anyNA(g) || any(g == Inf)) stop("log-emission densities must not be NA or +Inf.")
  z <- g == -Inf
  g[z] <- 0
  rc <- function(a) {
    res <- t(apply(a, 1L, cumsum))
    if (nrow(a) == 1L) res <- matrix(res, nrow = 1L)
    res
  }
  ZZ <- rc(z)
  storage.mode(ZZ) <- "integer"
  list(GG = rc(g), ZZ = ZZ)
}

# ── Building blocks ───────────────────────────────────────────────────────────
# A score is the pair c(z, v): the number z of zero-probability factors of a
# path and the sum v of the logs of its other factors. Its log-likelihood is
# v if z = 0 and -Inf otherwise. Scores are compared lexicographically, with a
# relative tolerance on v, exactly as in the C++ core.

.NONE <- c(Inf, 0)  # worse than every path

.factor <- function(x) if (x == -Inf) c(1, 0) else c(0, x)

.logp <- function(score) if (score[1L] == 0) score[2L] else -Inf

# a beats b: fewer zero factors, or as many and a larger v beyond the tolerance
.better <- function(a, b) {
  if (length(a) == 1L) a <- .factor(a)  # plain log-likelihoods are accepted too
  if (length(b) == 1L) b <- .factor(b)
  if (a[1L] != b[1L]) return(a[1L] < b[1L])
  a[2L] > b[2L] + 1e-12 * (1 + abs(b[2L]))
}

# Emissions of state i at observations a:b (a <= b)
.emis <- function(i, a, b, par) {
  z <- if (is.null(par$ZZ)) 0 else par$ZZ[i, b] - (if (a > 1L) par$ZZ[i, a - 1L] else 0L)
  c(z, par$GG[i, b] - (if (a > 1L) par$GG[i, a - 1L] else 0))
}

# `steps` self-transitions of state i (no factor if steps = 0)
.stay <- function(i, steps, par) {
  if (steps <= 0L) return(c(0, 0))
  qii <- par$qq[i, i]
  if (qii == -Inf) c(steps, 0) else c(0, steps * qii)
}

# Segment in state i on a:b
.seg <- function(i, a, b, par) .stay(i, b - a, par) + .emis(i, a, b, par)

# Entering state i at observation l from state x0
.entry <- function(i, l, x0, par) .factor(if (l == 1L) par$logPi[i] else par$qq[x0, i])

# Transition i -> j
.q <- function(i, j, par) .factor(par$qq[i, j])

# ── Path scores ───────────────────────────────────────────────────────────────

#' Log-probability of a path
#'
#' @param xx Path (states in 1, ..., m)
#' @param par Model parameters
#'
#' @return \eqn{\log P(X = x, Y = y)}
#' @keywords internal
G0 <- function(xx, par) {
  par <- .prepare_model(par)
  n <- par$n
  starts <- c(1L, which(diff(xx) != 0) + 1L)
  ends <- c(starts[-1L] - 1L, n)
  res <- .factor(par$logPi[xx[1L]])
  for (u in seq_along(starts)) {
    res <- res + .seg(xx[starts[u]], starts[u], ends[u], par)
    if (u > 1L) res <- res + .q(xx[ends[u - 1L]], xx[starts[u]], par)
  }
  .logp(res)
}

#' Log-probability of a path, computed in C++
#'
#' @inheritParams G0
#' @return \eqn{\log P(X = x, Y = y)}
#' @keywords internal
.path_logp <- function(xx, par) {
  par <- .prepare_model(par)
  path_logp_cpp(as.integer(xx), par$logPi, par$qq, par$GG, par$ZZ)
}

#' Score of a 1-, 2- or 3-segment path on a window
#'
#' @param l,r End points of the window
#' @param k1,k2 Change points: the segments are `l:(k1-1)`, `k1:(k2-1)` and
#'   `k2:r`
#' @param x0 State preceding the window (unused if `l = 1`)
#' @param i1,i2,i3 States of the segments
#' @param par Model parameters
#'
#' @return The score \code{c(z, v)} of the path: its number z of
#'   zero-probability factors and the sum v of the logs of the other factors
#' @name G_scores
#' @keywords internal
NULL

#' @rdname G_scores
G1 <- function(l, r, x0, i1, par) {
  .entry(i1, l, x0, par) + .seg(i1, l, r, par)
}

#' @rdname G_scores
G2 <- function(l, k1, r, x0, i1, i2, par) {
  .entry(i1, l, x0, par) + .seg(i1, l, k1 - 1L, par) + .q(i1, i2, par) +
    .seg(i2, k1, r, par)
}

#' @rdname G_scores
G3 <- function(l, k1, k2, r, x0, i1, i2, i3, par) {
  .entry(i1, l, x0, par) + .seg(i1, l, k1 - 1L, par) + .q(i1, i2, par) +
    .seg(i2, k1, k2 - 1L, par) + .q(i2, i3, par) + .seg(i3, k2, r, par)
}

# ── Best paths over the states ───────────────────────────────────────────────

#' Best 1-, 2- or 3-segment path on a window for given change points
#'
#' The maximum over the states, with ties resolved as in the C++ core: by the
#' order i1 for `argH1`, (i1, i2) for `argH2`, and (i2, then i1 and i3) for
#' `argH3`, whose maximum is computed in O(m^2) operations through the chain
#' structure of the 3-segment score.
#'
#' @inheritParams G_scores
#' @return `argH*`: a list with the change points `k_star`, the states
#'   `i_star`, the log-likelihood `h_star` of the best path and its score
#'   `score` (see [G_scores]); `H*`: the score.
#' @name argH
#' @keywords internal
NULL

#' @rdname argH
#' @export
argH1 <- function(l, r, x0, par) {
  i_star <- 1L
  best <- .NONE
  for (i in seq_len(par$m)) {
    v <- G1(l, r, x0, i, par)
    if (.better(v, best)) { i_star <- i; best <- v }
  }
  list(k_star = NULL, i_star = i_star, h_star = .logp(best), score = best)
}

#' @rdname argH
#' @export
argH2 <- function(l, k1, r, x0, par) {
  m <- par$m
  if (m < 2L) return(list(k_star = k1, i_star = c(1L, 1L), h_star = -Inf, score = .NONE))
  a  <- lapply(seq_len(m), function(i) .entry(i, l, x0, par) + .seg(i, l, k1 - 1L, par))
  cc <- lapply(seq_len(m), function(i) .seg(i, k1, r, par))
  i_star <- c(1L, 2L)
  best <- .NONE
  for (i1 in seq_len(m)) for (i2 in seq_len(m)) {
    if (i2 == i1) next
    v <- a[[i1]] + .q(i1, i2, par) + cc[[i2]]
    if (.better(v, best)) { i_star <- c(i1, i2); best <- v }
  }
  list(k_star = k1, i_star = i_star, h_star = .logp(best), score = best)
}

#' @rdname argH
#' @export
argH3 <- function(l, k1, k2, r, x0, par) {
  m <- par$m
  if (m < 2L) return(list(k_star = c(k1, k2), i_star = c(2L, 1L, 2L), h_star = -Inf, score = .NONE))
  a  <- lapply(seq_len(m), function(i) .entry(i, l, x0, par) + .seg(i, l, k1 - 1L, par))
  cc <- lapply(seq_len(m), function(i) .seg(i, k2, r, par))
  i_star <- c(2L, 1L, 2L)
  best <- .NONE
  for (i2 in seq_len(m)) {
    j1 <- j3 <- if (i2 == 1L) 2L else 1L
    A <- C <- .NONE
    for (j in seq_len(m)) {
      if (j == i2) next
      u <- a[[j]] + .q(j, i2, par)
      if (.better(u, A)) { A <- u; j1 <- j }
      w <- .q(i2, j, par) + cc[[j]]
      if (.better(w, C)) { C <- w; j3 <- j }
    }
    t <- A + .seg(i2, k1, k2 - 1L, par) + C
    if (.better(t, best)) { i_star <- c(j1, i2, j3); best <- t }
  }
  list(k_star = c(k1, k2), i_star = i_star, h_star = .logp(best), score = best)
}

#' @rdname argH
H1 <- function(l, r, x0, par) argH1(l, r, x0, par)$score

#' @rdname argH
H2 <- function(l, k1, r, x0, par) argH2(l, k1, r, x0, par)$score

#' @rdname argH
H3 <- function(l, k1, k2, r, x0, par) argH3(l, k1, k2, r, x0, par)$score
