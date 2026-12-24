# User-facing interface: qats(), hmm_par() and the methods of class "qats".

#' Decode a hidden Markov model with QATS
#'
#' Estimates the sequence of hidden states of a hidden Markov model with
#' Quick Adaptive Ternary Segmentation (QATS). The estimate is built segment by
#' segment: each window of the current partition is either accepted as one
#' constant segment or split into two or three segments by an approximate
#' (optimistic) search over the change points. The cost per window is
#' \eqn{O(m^2 \log n)} for \eqn{m} states and \eqn{n} observations, so a
#' sequence with \eqn{s} segments is decoded in roughly
#' \eqn{O(s m^2 \log n)} operations once the cumulative sums `GG` are
#' available.
#'
#' Emission densities may vanish (`-Inf` in `g_mseq`) and transitions may have
#' probability zero (`-Inf` in `qq`). Scores then count the zero factors
#' first, so QATS looks for a path of positive probability; the `n_zero`
#' element of the result says whether it found one.
#'
#' @param par Model, as returned by [set.par()], [sample.HMM()] or [hmm_par()]:
#'   a list with `n`, `m`, `logPi` (log initial probabilities, length `m`),
#'   `qq` (log transition matrix, `m` x `m`) and `GG` (`m` x `n` matrix of
#'   cumulative sums of the log emission densities, row `i` for state `i`).
#'   When some emission densities are zero, `g_mseq` (or `f_mseq`) must be
#'   present too.
#' @param d0 Optimistic search stops and scans exhaustively once its interval
#'   has at most `d0` points. Default 3.
#' @param n.seeds Number of starting points of the alternating search for
#'   three segments. Default 3.
#' @param rotate Logical; tilt the one-dimensional searches so that they
#'   compare slopes rather than levels. Default `FALSE`.
#' @param init Optional initial partition, given by the left endpoints of its
#'   intervals: an increasing integer vector starting at 1. Each interval is
#'   segmented on its own, with the last state of its left neighbour as
#'   context.
#' @param path Logical; if `TRUE` (default), also return the full state
#'   sequence. The segments alone take \eqn{O(s)} memory.
#' @param engine `"cpp"` (default) or `"R"`, a slow reference implementation
#'   of the same algorithm, meant for testing.
#' @param pairwise Logical, experimental: its behaviour may change in a
#'   later version. If `TRUE`, the search for two segments runs one
#'   optimistic search per ordered pair of states instead of one search of
#'   the maximum over the pairs. Same order of cost; for a fixed pair the
#'   searched function has fewer local maxima. Default `FALSE` (the
#'   algorithm of the paper).
#' @param check Integer \eqn{G \ge 0}. If positive, a window about to be
#'   accepted as constant is first checked for a segment of another state on
#'   a grid of \eqn{G} points, at a cost of \eqn{O(mG + m^3)} per window;
#'   this finds short segments that the optimistic search misses (in data
#'   without noise, any segment longer than about \eqn{2/G} of the window;
#'   with noise, such a segment can still be missed). A value at least the
#'   length of the sequence checks every point, at a cost of \eqn{O(m L + m^3)}
#'   per window of length \eqn{L}. Default 256, which costs about 13\% more
#'   time in the median setting of the README's study; `check = 0` gives the algorithm of the article.
#'
#' @return An object of class `"qats"`, a list with
#'   \describe{
#'     \item{segments}{data frame with columns `start`, `end` and `state`,
#'       one row per maximal constant run of the path}
#'     \item{path}{integer vector of length `n` (`NULL` if `path = FALSE`;
#'       `as.integer(fit)` expands the segments)}
#'     \item{logp}{log-probability of the decoded path and the observations,
#'       \eqn{\log P(X = \hat x, Y = y)}; `-Inf` if the path has probability
#'       zero}
#'     \item{n_zero}{number of zero-probability factors of the path (0 for a
#'       path of positive probability)}
#'     \item{n_windows}{number of windows examined (`NA` for `engine = "R"`)}
#'     \item{time}{elapsed time in seconds}
#'     \item{n, m, options, engine, call}{size of the problem and settings}
#'   }
#' @seealso [QATS.CPP()] and [QATS.R()], the lower-level interfaces used in
#'   the paper's simulations; [Viterbi.CPP()] for the exact maximiser.
#' @references Mösching, A., Li, H. and Munk, A. (2026). Quick Adaptive
#'   Ternary Segmentation: an efficient decoding procedure for hidden Markov
#'   models. *Journal of Computational and Graphical Statistics*, 35(2),
#'   865--879. \doi{10.1080/10618600.2025.2572328}
#' @examples
#' set.seed(1)
#' m  <- 3
#' pp <- matrix(0.001 / (m - 1), m, m); diag(pp) <- 0.999
#' sim <- sample.HMM(n = 1e4, m = m, pp = pp,
#'                   emi.param = list(mu = 1:m, sigma = rep(0.5, m)))
#' fit <- qats(sim)
#' fit
#' head(fit$segments)
#' mean(fit$path != sim$xx)  # misclassification rate
#' @export
qats <- function(par, d0 = 3L, n.seeds = 3L, rotate = FALSE, init = NULL,
                 path = TRUE, engine = c("cpp", "R"), pairwise = FALSE,
                 check = 256L) {
  engine <- match.arg(engine)
  call   <- match.call()
  par    <- .prepare_model(.complete_par(par))
  opts   <- .validate_opts(list(d0 = d0, n.seeds = n.seeds, rotate = rotate,
                                pairwise = pairwise, check = check), par)
  stopifnot(is.logical(path), length(path) == 1L, !is.na(path))
  left0 <- .init_left(init, par$n)

  if (engine == "cpp") {
    res <- qats_decode_cpp(par$logPi, par$qq, par$GG, par$ZZ, left0,
                           opts$d0, opts$n.seeds, opts$rotate, 1L, path,
                           opts$pairwise, opts$check)
    n_windows <- res$n_windows
    time      <- res$time
  } else {
    SS  <- unname(cbind(left0, c(left0[-1L] - 1L, par$n)))
    t0  <- Sys.time()
    res <- .qats_reference(par, opts, SS)
    time <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    n_windows <- NA_integer_
    if (path) res$xx <- rep(res$state, diff(c(res$left, par$n + 1L)))
  }
  # Accepted windows next to each other may share a state: merge them so that
  # each row of `segments` is a maximal constant run.
  keep  <- c(TRUE, diff(res$state) != 0L)
  left  <- as.integer(res$left)[keep]
  state <- as.integer(res$state)[keep]

  structure(
    list(
      segments  = data.frame(start = left,
                             end   = c(left[-1L] - 1L, as.integer(par$n)),
                             state = state),
      path      = if (path) as.integer(res$xx) else NULL,
      logp      = unname(res$logp),
      n_zero    = as.integer(unname(res$n_zero)),
      n_windows = as.integer(n_windows),
      time      = time,
      n         = as.integer(par$n),
      m         = as.integer(par$m),
      options   = list(d0 = opts$d0, n.seeds = opts$n.seeds,
                       rotate = opts$rotate, pairwise = opts$pairwise,
                       check = opts$check, init = left0),
      engine    = engine,
      call      = call
    ),
    class = "qats"
  )
}

#' Build a model from log emission densities
#'
#' For emission distributions other than those of [set.par()], compute the
#' log densities yourself and pass them here.
#'
#' @param Pi Initial distribution (length `m`).
#' @param pp Transition matrix (`m` x `m`, rows summing to one).
#' @param log.emis `m` x `n` matrix: `log.emis[i, k]` is the log density of
#'   observation `k` under state `i`. `-Inf` (zero density) is allowed.
#' @param yy Optional observations, kept for plotting.
#' @return A model list accepted by [qats()] and by the competitors
#'   ([Viterbi.CPP()], [PMAP.CPP()], ...).
#' @examples
#' # Poisson emissions with rates 1, 5 and 10
#' set.seed(2)
#' xx <- rep(1:3, c(300, 400, 300))
#' yy <- rpois(length(xx), c(1, 5, 10)[xx])
#' g  <- t(sapply(c(1, 5, 10), function(l) dpois(yy, l, log = TRUE)))
#' pp <- matrix(0.001, 3, 3); diag(pp) <- 0.998
#' fit <- qats(hmm_par(rep(1, 3) / 3, pp, g, yy))
#' fit$segments
#' @export
hmm_par <- function(Pi, pp, log.emis, yy = NULL) {
  stopifnot(is.numeric(Pi), is.matrix(pp), is.numeric(pp),
            is.matrix(log.emis), is.numeric(log.emis))
  m <- length(Pi)
  n <- ncol(log.emis)
  if (any(dim(pp) != c(m, m)) || nrow(log.emis) != m) {
    stop("Pi, pp and log.emis must have m, m x m and m x n entries.")
  }
  if (anyNA(Pi) || anyNA(pp) || any(Pi < 0) || any(pp < 0) ||
      abs(sum(Pi) - 1) > 1e-8 || any(abs(rowSums(pp) - 1) > 1e-8)) {
    stop("Pi and the rows of pp must be probability vectors.")
  }
  if (anyNA(log.emis) || any(log.emis == Inf)) {
    stop("log.emis must not contain NA, NaN or +Inf.")
  }
  list(yy = yy, n = n, m = m, mseq = seq_len(m),
       Pi = Pi, logPi = log(Pi), pp = pp, qq = log(pp),
       f_mseq = exp(log.emis), g_mseq = log.emis, GG = .row_cumsum(log.emis))
}

#' @export
print.qats <- function(x, ...) {
  s <- nrow(x$segments)
  cat("QATS decoding of ", x$n, " observations with ", x$m, " states\n",
      sep = "")
  cat("  segments:       ", s, " (", s - 1L, " change points)\n", sep = "")
  cat("  log-likelihood: ", format(x$logp, digits = 8), "\n", sep = "")
  if (x$n_zero > 0L) {
    cat("  warning: the path has ", x$n_zero,
        " zero-probability factors\n", sep = "")
  }
  cat("  time:           ", format(x$time * 1e3, digits = 3), " ms (",
      x$engine, ")\n", sep = "")
  invisible(x)
}

#' @export
summary.qats <- function(object, ...) {
  seg <- object$segments
  len <- seg$end - seg$start + 1L
  occ <- tabulate(rep(seg$state, len), nbins = object$m)
  structure(
    list(n = object$n, m = object$m, n_segments = nrow(seg),
         logp = object$logp, n_zero = object$n_zero,
         occupancy = stats::setNames(occ / object$n, seq_len(object$m)),
         segment_length = summary(len), time = object$time,
         n_windows = object$n_windows),
    class = "summary.qats"
  )
}

#' @export
print.summary.qats <- function(x, ...) {
  cat("QATS decoding: ", x$n, " observations, ", x$m, " states, ",
      x$n_segments, " segments\n", sep = "")
  cat("log-likelihood: ", format(x$logp, digits = 8),
      if (x$n_zero > 0L) paste0(" (", x$n_zero, " zero factors)"), "\n",
      sep = "")
  cat("\nFraction of time in each state:\n")
  print(round(x$occupancy, 4))
  cat("\nSegment lengths:\n")
  print(x$segment_length)
  invisible(x)
}

#' @export
as.integer.qats <- function(x, ...) {
  if (!is.null(x$path)) return(x$path)
  rep(x$segments$state, x$segments$end - x$segments$start + 1L)
}

#' Plot a QATS decoding
#'
#' @param x Object returned by [qats()].
#' @param par Optional model with observations `yy`: if given, the
#'   observations are drawn with the decoded path on top (at the state means
#'   `par$emi.param$mu` when available).
#' @param ... Passed to [graphics::plot()].
#' @return `x`, invisibly.
#' @export
plot.qats <- function(x, par = NULL, ...) {
  xx <- as.integer(x)
  yy <- if (!is.null(par)) par$yy else NULL
  if (is.null(yy)) {
    graphics::plot(seq_along(xx), xx, type = "s", xlab = "k",
                   ylab = "state", yaxt = "n", ...)
    graphics::axis(2, at = seq_len(x$m))
  } else {
    graphics::plot(seq_along(yy), yy, pch = 16, cex = 0.3, col = "grey50",
                   xlab = "k", ylab = "y", ...)
    mu  <- par$emi.param$mu
    lev <- if (!is.null(mu) && length(mu) == x$m) mu[xx] else xx
    graphics::lines(seq_along(xx), lev, type = "s", col = "#e34a33", lwd = 2)
  }
  invisible(x)
}

# ── Helpers ───────────────────────────────────────────────────────────────────

# Row-wise cumulative sums of a matrix, kept a matrix when it has one row.
.row_cumsum <- function(a) {
  res <- t(apply(a, 1L, cumsum))
  if (nrow(a) == 1L) res <- matrix(res, nrow = 1L)
  res
}

# Fill in GG, n and m when a model list is given without them.
.complete_par <- function(par) {
  if (!is.list(par)) stop("par must be a list (see set.par() or hmm_par()).")
  if (is.null(par$GG) && is.matrix(par$g_mseq)) {
    par$GG <- .row_cumsum(par$g_mseq)
  }
  if (is.null(par$m) && !is.null(par$logPi)) par$m <- length(par$logPi)
  if (is.null(par$n) && is.matrix(par$GG)) par$n <- ncol(par$GG)
  par
}

# Left endpoints of the initial partition (1-based), validated.
.init_left <- function(init, n) {
  if (is.null(init)) return(1L)
  if (!is.numeric(init) || length(init) < 1L || anyNA(init) ||
      any(init != round(init)) || init[1L] != 1 || any(diff(init) <= 0) ||
      init[length(init)] > n) {
    stop("init must be an increasing integer vector of left endpoints, ",
         "starting at 1 and at most n.")
  }
  as.integer(init)
}
