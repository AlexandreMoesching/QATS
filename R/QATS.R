# ── Internal helpers ──────────────────────────────────────────────────────────

#' Validate and fill in default QATS options
#'
#' @param opts A list of options (partially or fully specified).
#' @param par  The HMM parameter list (used only to check SS bounds).
#' @return A fully validated and completed opts list.
#' @keywords internal
.validate_opts <- function(opts, par) {
  stopifnot(is.list(opts))

  if (is.null(opts$n.seeds)) {
    opts$n.seeds <- 3L
  } else {
    stopifnot(is.numeric(opts$n.seeds), length(opts$n.seeds) == 1L,
              opts$n.seeds >= 1L)
  }

  if (is.null(opts$d0)) {
    opts$d0 <- 3L
  } else {
    stopifnot(is.numeric(opts$d0), length(opts$d0) == 1L, opts$d0 >= 1L)
  }

  if (is.null(opts$rotate)) {
    opts$rotate <- FALSE
  } else {
    stopifnot(is.logical(opts$rotate), length(opts$rotate) == 1L)
  }

  if (is.null(opts$pairwise)) {
    opts$pairwise <- FALSE
  } else {
    stopifnot(is.logical(opts$pairwise), length(opts$pairwise) == 1L,
              !is.na(opts$pairwise))
  }

  if (is.null(opts$check)) {
    opts$check <- 256L
  } else {
    stopifnot(is.numeric(opts$check), length(opts$check) == 1L,
              opts$check >= 0, opts$check == round(opts$check))
    opts$check <- as.integer(opts$check)
  }

  opts
}

#' Validate and normalise the SS / UU initial-partition fields
#'
#' @param opts   Opts list (already validated by .validate_opts).
#' @param par    HMM parameter list.
#' @return A list with elements \code{SS} and \code{UU}.
#' @keywords internal
.parse_SS <- function(opts, par) {
  if (is.null(opts$SS)) {
    return(list(SS = matrix(c(1L, as.integer(par$n)), nrow = 1L), UU = 1L))
  }
  SS <- opts$SS
  if (!is.matrix(SS) || !is.numeric(SS) || ncol(SS) != 2L || nrow(SS) < 1L ||
      anyNA(SS) || any(SS != round(SS))) {
    stop("opts$SS must be an integer matrix with two columns [l, r].")
  }
  storage.mode(SS) <- "integer"
  U <- nrow(SS)
  if (SS[1L, 1L] != 1L || SS[U, 2L] != par$n || any(SS[, 1L] > SS[, 2L]) ||
      (U > 1L && any(SS[-1L, 1L] != SS[-U, 2L] + 1L))) {
    stop("opts$SS must partition 1:n into consecutive intervals: ",
         "SS[1, 1] = 1, SS[nrow(SS), 2] = n, l <= r in every row, ",
         "and each l equal to the previous r + 1.")
  }
  list(SS = SS, UU = U)
}

#' Validate the common par object
#' @keywords internal
.validate_par <- function(par) {
  stopifnot(
    is.list(par),
    is.numeric(par$n),     length(par$n)     == 1L, par$n >= 1L,
    is.numeric(par$m),     length(par$m)     == 1L, par$m >= 1L,
    is.numeric(par$logPi), length(par$logPi) == par$m,
    is.matrix(par$qq),     is.numeric(par$qq), all(dim(par$qq) == c(par$m, par$m)),
    is.matrix(par$GG),     is.numeric(par$GG), all(dim(par$GG) == c(par$m, par$n))
  )
}

# ── Main exported functions ───────────────────────────────────────────────────

#' Quick Adaptive Ternary Segmentation (pure R)
#'
#' Given an HMM parameter object, do a greedy ternary segmentation of the
#' observation sequence by repeatedly inserting up to two change-points per
#' segment where they most improve the log-likelihood.
#'
#' @param par  A list with components
#'   \describe{
#'     \item{n}{(integer) length of the sequence}
#'     \item{m}{(integer) number of hidden states}
#'     \item{logPi}{(numeric vector length m) initial log-probabilities}
#'     \item{qq}{(matrix m×m) log-transition matrix}
#'     \item{GG}{(matrix m×n) cumulative log-emissions}
#'   }
#' @param opts  A list of options
#'   \describe{
#'     \item{n.seeds}{(integer ≥ 1) number of seeds for optimistic search (default 3)}
#'     \item{d0}{(integer ≥ 1) minimum window width (default 3)}
#'     \item{SS}{(integer matrix, n_segments × 2) optional initial partition; each row \[l, r\]}
#'     \item{rotate}{(logical) apply linear rotation adjustment (default FALSE)}
#'     \item{pairwise}{(logical, experimental) one 2-segment search per pair
#'       of states (default FALSE); see [qats()]}
#'     \item{check}{(integer ≥ 0) grid size of the check before accepting a
#'       window as constant (default 256; 0 gives the algorithm of the
#'       article); see [qats()]}
#'   }
#' @return A list with
#'   \describe{
#'     \item{xx}{(integer vector length n) estimated hidden path}
#'     \item{logp}{(numeric) log-probability of \code{xx}}
#'     \item{time}{\code{difftime} object giving the elapsed (wall-clock) time}
#'   }
#' @examples
#' \dontrun{
#' set.seed(1)
#' par <- sample.HMM(
#'   n = 200, m = 3, K = 5,
#'   emi.dist = "normal",
#'   emi.param = list(mu = 1:3, sigma = rep(1, 3))
#' )
#' res <- QATS.R(par)
#' str(res)
#' }
#' @export
QATS.R <- function(par,
                   opts = list()) {
  par  <- .prepare_model(par)
  opts <- .validate_opts(opts, par)
  SS   <- .parse_SS(opts, par)$SS
  time <- Sys.time()
  res  <- .qats_reference(par, opts, SS)
  time <- difftime(Sys.time(), time, units = "secs")
  xx   <- rep(res$state, diff(c(res$left, par$n + 1L)))
  list(xx = xx, logp = res$logp, time = time)
}

# First observation t in l:r with f_i(y_t) = 0, or NA
.first_zero <- function(par, i, l, r) {
  if (is.null(par$ZZ)) return(NA_integer_)
  base <- if (l > 1L) par$ZZ[i, l - 1L] else 0L
  l - 1L + which(par$ZZ[i, l:r] > base)[1L]
}

#' QATS main loop (R reference implementation)
#'
#' Mirrors \code{qats::decode()} in C++. Pending windows are kept on a stack
#' with the leftmost window on top, so that windows are examined from left to
#' right and the state preceding the current window is that of the last
#' accepted window. A window is split when its best 2- or 3-segment path beats
#' its best constant path, and otherwise accepted with the best constant path.
#'
#' @param par Prepared model parameters (see \code{.prepare_model()})
#' @param opts Validated options
#' @param SS Initial partition (matrix with rows \[l, r\])
#' @return A list with the left end points \code{left} and states
#'   \code{state} of the final partition and the log-probability \code{logp}
#'   of the decoded path.
#' @keywords internal
.qats_reference <- function(par, opts, SS) {
  check <- isTRUE(opts$check > 0L) && par$m >= 2L
  pending <- lapply(rev(seq_len(nrow(SS))), function(u) SS[u, ])
  left <- integer(0)
  state <- integer(0)
  score <- c(0, 0)
  while (length(pending) > 0L) {
    lr <- pending[[length(pending)]]
    pending[[length(pending)]] <- NULL
    l <- lr[1L]
    r <- lr[2L]
    x0 <- if (length(state) > 0L) state[length(state)] else 1L
    one <- argH1(l, r, x0, par)
    split <- NULL
    if (par$m >= 2L && r - l + 1L == 2L) {
      split <- argH2(l, r, r, x0, par)
    } else if (par$m >= 2L && r - l + 1L >= 3L) {
      b2 <- if (isTRUE(opts$pairwise)) .OSH2_pairwise(l, r, x0, par, opts) else
        OSH2(l, r, x0, par, opts)
      b3 <- OSH3(l, r, x0, par, opts)
      split <- if (.better(b3$score, b2$score)) b3 else b2  # ties: fewer change points
    }
    t <- if (one$score[1L] > 0 && par$m >= 2L && r > l) .first_zero(par, one$i_star, l, r) else NA
    if (!is.na(t)) {
      # The best constant path has vanishing emission densities: also try the
      # splits that isolate its first impossible observation t.
      cands <- list()
      if (t > l) cands <- c(cands, list(argH2(l, t, r, x0, par)))
      if (t < r) cands <- c(cands, list(argH2(l, t + 1L, r, x0, par)))
      if (t > l && t < r) cands <- c(cands, list(argH3(l, t, t + 1L, r, x0, par)))
      for (cd in cands) if (.better(cd$score, split$score)) split <- cd
    }
    if (check && r - l + 1L >= 3L &&
        !(!is.null(split) && .better(split$score, one$score))) {
      cd <- .grid_check(l, r, x0, one$i_star, opts$check, par)
      if (!is.null(cd) && .better(cd$score, one$score)) split <- cd
    }
    if (!is.null(split) && .better(split$score, one$score)) {
      bounds <- c(l, split$k_star, r + 1L)
      for (j in rev(seq_len(length(bounds) - 1L))) {
        pending[[length(pending) + 1L]] <- c(bounds[j], bounds[j + 1L] - 1L)
      }
    } else {
      left  <- c(left, l)
      state <- c(state, one$i_star)
      score <- score + one$score
    }
  }
  list(left = left, state = state, logp = .logp(score), n_zero = score[1L])
}

#' Quick Adaptive Ternary Segmentation (C++ backend)
#'
#' Exactly like \code{QATS.R()}, but delegates the inner loop to the C++
#' implementation for maximum performance, and optionally times repeated runs.
#'
#' @inheritParams QATS.R
#' @param opts  Same as \code{QATS.R()} with one extra field:
#'   \describe{
#'     \item{n.rep}{(integer ≥ 1) repetitions for timing (default 1)}
#'   }
#'
#' @return A list with
#'   \describe{
#'     \item{xx}{(integer vector length n) estimated hidden path}
#'     \item{logp}{(numeric) log-probability of \code{xx}}
#'     \item{time}{(numeric) average seconds per call}
#'     \item{time_ms}{(numeric) average microseconds per call}
#'   }
#' @export
QATS.CPP <- function(par,
                     opts = list()) {
  par  <- .prepare_model(par)
  opts <- .validate_opts(opts, par)
  if (is.null(opts$n.rep)) {
    opts$n.rep <- 1L
  } else {
    stopifnot(is.numeric(opts$n.rep), length(opts$n.rep) == 1L,
              opts$n.rep >= 1L)
  }
  SS  <- .parse_SS(opts, par)$SS
  res <- qats_decode_cpp(par$logPi, par$qq, par$GG, par$ZZ, SS[, 1L],
                         opts$d0, opts$n.seeds, opts$rotate, opts$n.rep, TRUE,
                         opts$pairwise, opts$check)
  list(xx = res$xx, logp = res$logp, time = res$time, time_ms = res$time * 1e6)
}

#' Quick Adaptive Ternary Segmentation – Step-by-Step Display
#'
#' An interactive variant of QATS that pauses after each partition update and
#' plots the current segmentation, the Viterbi path, and the true hidden
#' sequence.
#'
#' @param xx.0   Integer vector of length \code{n}: true hidden-state sequence.
#' @param xx.Vit Integer vector of length \code{n}: Viterbi-estimated sequence.
#' @inheritParams QATS.R
#'
#' @return A list with
#'   \describe{
#'     \item{xx}{(integer vector length n) estimated hidden path}
#'     \item{logp}{(numeric) log-probability of \code{xx}}
#'   }
#'
#' @examples
#' \dontrun{
#' set.seed(1)
#' par    <- sample.HMM(n = 100, m = 3, K = 5,
#'                      emi.dist = "normal",
#'                      emi.param = list(mu = 1:3, sigma = rep(1, 3)))
#' resVit <- Viterbi.CPP(par)
#' QATS.display(par$xx, resVit$xx, par)
#' }
#' @export
QATS.display <- function(xx.0, xx.Vit, par,
                         opts = list()) {
  stopifnot(
    is.numeric(xx.0), is.numeric(xx.Vit),
    length(xx.0) == length(xx.Vit)
  )
  par  <- .prepare_model(par)
  stopifnot(par$n == length(xx.0))
  opts <- .validate_opts(opts, par)
  part <- .parse_SS(opts, par)
  SS   <- part$SS
  UU   <- part$UU

  x0 <- 1L
  u  <- 1L
  n  <- par$n
  CP <- (2L:n)[xx.0[1L:(n - 1L)] != xx.0[2L:n]]

  tmp <- argH1(1L, par$n, x0, par)
  zz  <- rep(tmp$i_star, UU)

  xx <- xx_SS.zz(SS, zz)
  display.0(xx.0, xx.Vit, xx, par, SS)
  cat("Next search interval: ", u, "\nPress [enter] to continue\n", sep = "")
  readline()

  while (u <= UU) {
    lu <- SS[u, 1L]; ru <- SS[u, 2L]; Su <- lu:ru; du <- length(Su)
    x0 <- if (u > 1L) zz[u - 1L] else 1L

    if (du > 1L) {
      tmp.plot1 <- H2_vec(Su, du, x0, par)
      tmp.plot2 <- if (du > 2L) H3_mat(Su, du, x0, par)
                   else         list(res = NULL, t_star = NULL)
      display.1(xx.0, xx.Vit, xx, par, SS, NULL, CP, lu,
                tmp.plot1$res, tmp.plot1$t_star, NULL,
                tmp.plot2$res, tmp.plot2$t_star, NULL)
      cat("Function to maximize with exact maximum (black)\n",
          "Press [enter] to continue\n", sep = "")
      readline()
    } else {
      cat("Length of partition = 1, nothing to look for...\n",
          "Press [enter] to continue\n", sep = "")
      readline()
    }

    if (du == 1L || par$m < 2L) {
      k_star <- NULL; i_star <- 1L; h_star <- .NONE
    } else if (du == 2L) {
      tmp1   <- OSH2(lu, ru, x0, par, opts)
      k_star <- tmp1$k_star; i_star <- tmp1$i_star; h_star <- tmp1$score
    } else {
      tmp1 <- OSH2(lu, ru, x0, par, opts)
      tmp2 <- OSH3(lu, ru, x0, par, opts)
      if (!.better(tmp2$score, tmp1$score)) {
        k_star <- tmp1$k_star; i_star <- tmp1$i_star; h_star <- tmp1$score
      } else {
        k_star <- tmp2$k_star; i_star <- tmp2$i_star; h_star <- tmp2$score
      }
    }

    if (du > 1L) {
      if (length(k_star) == 0L) {
        cat("No maximum found\nPress [enter] to continue\n")
      } else {
        k2_arg <- if (du == 2L) NULL else t(tmp2$k_star)
        display.1(xx.0, xx.Vit, xx, par, SS, NULL, CP, lu,
                  tmp.plot1$res, tmp.plot1$t_star, tmp1$k_star,
                  tmp.plot2$res, tmp.plot2$t_star, k2_arg)
        cat(if (length(k_star) == 1L) "One change point found.\n"
            else                       "Two change points found.\n")
      }
      readline()
    }

    tmp          <- argH1(lu, ru, x0, par)
    h_star.const <- tmp$h_star
    i_star.const <- tmp$i_star

    if (.better(h_star, tmp$score)) {
      SS <- rbind(
        if (u > 1L) SS[seq_len(u - 1L), , drop = FALSE] else NULL,
        cbind(c(lu, k_star), c(k_star - 1L, ru)),
        if (u < UU) SS[seq(u + 1L, UU), , drop = FALSE] else NULL
      )
      zz  <- c(zz[seq_len(u - 1L)], i_star, zz[u + seq_len(UU - u)])
      UU  <- length(zz)
    } else {
      zz[u] <- i_star.const
      u      <- u + 1L
      k_star <- NULL
    }

    xx <- xx_SS.zz(SS, zz)
    display.0(xx.0, xx.Vit, xx, par, SS, k_star)
    if (!is.null(k_star)) cat("New change point(s) added (green)\n")
    else                   cat("No new change point\n")
    if (u <= UU) {
      cat("Next search interval: ", u, "\nPress [enter] to continue\n", sep = "")
      readline()
    }
  }

  xx   <- xx_SS.zz(SS, zz)
  logp <- .path_logp(xx, par)
  cat("Final fit\n")
  graphics::par(mfrow = c(1, 1), mar = c(4.2, 4.2, 0.2, 0.2))
  display.result(xx.0, xx.Vit, xx, par)
  list(xx = xx, logp = logp)
}

# ── Optimistic search primitives (internal) ───────────────────────────────────

#' Basic one-dimensional optimistic (ternary) search
#'
#' @param L      Integer: left boundary (inclusive).
#' @param R      Integer: right boundary (inclusive), must satisfy R > L.
#' @param d0     Integer ≥ 1: minimum search window width before full scan.
#' @param fun    Function of one integer k returning a numeric score.
#' @param argfun Function of one integer k returning a list with at least
#'   \code{h_star} (numeric score) and \code{i_star} (associated states).
#' @param M      Integer: first probe; the default probe is used if M lies
#'   outside \code{[L, R]}.
#'
#' @return A list with \code{k_star}, \code{i_star}, and \code{h_star}.
#' @keywords internal
OS <- function(L, R, d0, fun, argfun, M = -1L) {
  nu <- 0.5
  if (M < L || M > R) M <- floor((L + nu * R) / (1 + nu))
  HM <- fun(M)
  while (R - L > d0) {
    right_larger <- (R - M > M - L)
    W <- if (right_larger) ceiling(R - nu * (R - M)) else ceiling(L + nu * (M - L))
    if (W == L || W == R) break
    HW <- fun(W)
    if (.better(HW, HM)) {
      if (right_larger) L <- M else R <- M
      M <- W; HM <- HW
    } else {
      if (right_larger) R <- W else L <- W
    }
  }
  # Final scan of [L, R]. It starts at M and moves only on a strict
  # improvement, so that on ties the point M, which is at least as high as
  # every point probed so far, is kept. This makes the result a local maximum.
  best <- argfun(M)
  k_star <- M
  for (k in seq.int(L, R)) {
    if (k == M) next
    tmp <- argfun(k)
    if (.better(.score_of(tmp), .score_of(best))) { k_star <- k; best <- tmp }
  }
  list(k_star = k_star, i_star = best$i_star, h_star = best$h_star, score = .score_of(best))
}

# Score of a result of argfun: its `score`, or its log-likelihood `h_star`
.score_of <- function(res) if (is.null(res$score)) .factor(res$h_star) else res$score

#' One-dimensional search, possibly tilted
#'
#' Optimistic search of \code{fun} on \code{L:R}, or of the tilted
#' \code{fun(k) - a k} if \code{opts$rotate}, where a is the slope between the
#' end points. The final scan uses \code{argfun}, which is never tilted.
#'
#' @inheritParams OS
#' @param opts Validated options
#' @keywords internal
.search_1d <- function(L, R, M, opts, fun, argfun) {
  a <- 0
  if (opts$rotate && L < R) {
    fR <- fun(R); fL <- fun(L)
    if (fR[1L] == fL[1L]) a <- (fR[2L] - fL[2L]) / (R - L)
    if (!is.finite(a)) a <- 0
  }
  if (a == 0) return(OS(L, R, opts$d0, fun, argfun, M))
  OS(L, R, opts$d0, function(k) fun(k) - c(0, a * k), argfun, M)
}

#' Best 2-segment path on a window by optimistic search
#'
#' @param l,r End points of the window
#' @param x0 State preceding the window
#' @param par Prepared model parameters
#' @param opts Validated options
#' @keywords internal
OSH2 <- function(l, r, x0, par, opts) {
  .search_1d(l + 1L, r, -1L, opts,
             function(k) H2(l, k, r, x0, par),
             function(k) argH2(l, k, r, x0, par))
}

#' Best 3-segment path on a window
#'
#' Alternating searches from \code{opts$n.seeds} seeds on windows longer than
#' \code{opts$d0 + 1}, and a full search otherwise.
#'
#' @inheritParams OSH2
#' @keywords internal
OSH3 <- function(l, r, x0, par, opts) {
  k_star <- c(l + 1L, l + 2L)
  h_star <- .NONE
  if (r - l > opts$d0) {
    seeds <- unique(floor(
      l + 2L + seq_len(opts$n.seeds) / (opts$n.seeds + 1L) * (r - l - 1L)
    ))
    for (s in seeds) {
      tmp <- OSH3_k0(c(-1L, s), l, r, x0, par, opts)
      if (.better(tmp$score, h_star)) { h_star <- tmp$score; k_star <- tmp$k_star }
    }
  } else {
    for (k1 in seq.int(l + 1L, r - 1L)) {
      for (k2 in seq.int(k1 + 1L, r)) {
        tmp <- H3(l, k1, k2, r, x0, par)
        if (.better(tmp, h_star)) { h_star <- tmp; k_star <- c(k1, k2) }
      }
    }
  }
  res <- argH3(l, k_star[1L], k_star[2L], r, x0, par)
  list(k_star = k_star, i_star = res$i_star, h_star = res$h_star, score = res$score)
}

#' Alternating search for the best 3-segment path from one seed
#'
#' Searches k1 with k2 fixed, then k2 with k1 fixed, and so on, while the
#' score increases (at most 20 rounds). When the pair reaches the diagonal
#' \code{k2 = k1 + 1}, searches along the diagonal.
#'
#' @param k0 Starting pair (\code{k0[1] = -1}: no first change point yet)
#' @inheritParams OSH2
#' @keywords internal
OSH3_k0 <- function(k0, l, r, x0, par, opts) {
  h_new <- h_old <- .NONE
  tau <- 0L; v <- 1L; v0 <- 20L
  while ((.better(h_new, h_old) && v < v0) || v == 1L) {
    h_old <- h_new
    if (tau == 0L) {
      k2 <- k0[2L]
      tmp <- .search_1d(l + 1L, k2 - 1L, k0[1L], opts,
                        function(k) H3(l, k, k2, r, x0, par),
                        function(k) argH3(l, k, k2, r, x0, par))
    } else {
      k1 <- k0[1L]
      tmp <- .search_1d(k1 + 1L, r, k0[2L], opts,
                        function(k) H3(l, k1, k, r, x0, par),
                        function(k) argH3(l, k1, k, r, x0, par))
    }
    k0[1L + tau] <- tmp$k_star
    if (k0[1L] + 1L == k0[2L]) {
      tmp <- .search_1d(l + 1L, r - 1L, k0[1L], opts,
                        function(k) H3(l, k, k + 1L, r, x0, par),
                        function(k) argH3(l, k, k + 1L, r, x0, par))
      k0 <- c(tmp$k_star, tmp$k_star + 1L)
    }
    h_new <- H3(l, k0[1L], k0[2L], r, x0, par)
    tau <- 1L - tau
    v <- v + 1L
  }
  res <- argH3(l, k0[1L], k0[2L], r, x0, par)
  list(k_star = k0, i_star = res$i_star, h_star = res$h_star, score = res$score)
}

#' Two-segment search with one optimistic search per pair of states
#'
#' For each ordered pair (a, b), a != b, searches k for the 2-segment path
#' with states (a, b) and change point k, then keeps the best pair. Mirrors
#' the C++ core with `pairwise = TRUE`.
#'
#' @inheritParams OSH2
#' @return As [OSH2()].
#' @keywords internal
.OSH2_pairwise <- function(l, r, x0, par, opts) {
  best <- .NONE
  bk <- r
  for (a in seq_len(par$m)) for (b in seq_len(par$m)) {
    if (a == b) next
    f   <- function(k) G2(l, k, r, x0, a, b, par)
    res <- .search_1d(l + 1L, r, -1L, opts, f,
                      function(k) list(score = f(k)))
    if (.better(res$score, best)) { best <- res$score; bk <- res$k_star }
  }
  argH2(l, bk, r, x0, par)
}

#' Check before accepting a window as constant
#'
#' Looks for a segment of a state b != a inside l:r on a grid of G + 1
#' points, through the largest increase of the cumulative log-likelihood
#' ratio D(k) = GG(b, k - 1) - GG(a, k - 1) + (k - 1)(q_bb - q_aa). Mirrors
#' `grid_check()` in the C++ core.
#'
#' @param l,r,x0 Window and preceding state
#' @param a State of the constant path
#' @param G Grid size
#' @param par Model parameters
#' @return The best candidate (as [argH2()] or [argH3()]), or `NULL`.
#' @keywords internal
.grid_check <- function(l, r, x0, a, G, par) {
  L <- r - l + 1L
  G <- min(G, L)
  # Models with zero probabilities (the Zeros scores of the C++ core): scores
  # are pairs (zero count, log of the rest), compared lexicographically
  zeros <- !is.null(par$ZZ) || any(par$logPi == -Inf) || any(par$qq == -Inf)
  cum <- function(i, k) if (k > 1L) par$GG[i, k - 1L] else 0
  cumz <- function(i, k) {
    if (k <= 1L) return(c(0, 0))
    c(if (is.null(par$ZZ)) 0 else par$ZZ[i, k - 1L], par$GG[i, k - 1L])
  }
  stay <- function(i, steps) {
    if (par$qq[i, i] == -Inf) c(steps, 0) else c(0, steps * par$qq[i, i])
  }
  best <- NULL
  for (b in seq_len(par$m)) {
    if (b == a) next
    if (zeros) {
      D <- function(k) (cumz(b, k) + stay(b, k - 1L)) - (cumz(a, k) + stay(a, k - 1L))
      dmin <- D(l); kmin <- l; gain <- c(Inf, 0); c1 <- -1L; c2 <- -1L
      for (g in seq_len(G)) {
        k <- l + (g * L) %/% G
        d <- D(k)
        if (.better(d - dmin, gain)) { gain <- d - dmin; c1 <- kmin; c2 <- k }
        if (.better(dmin, d)) { dmin <- d; kmin <- k }
      }
    } else {
      slope <- par$qq[b, b] - par$qq[a, a]
      D <- function(k) cum(b, k) - cum(a, k) + slope * (k - 1L)
      dmin <- D(l); kmin <- l; gain <- -Inf; c1 <- -1L; c2 <- -1L
      for (g in seq_len(G)) {
        k <- l + (g * L) %/% G
        d <- D(k)
        # same tolerance as the C++ core, so that ties go to the first pair
        if (.better(d - dmin, gain)) { gain <- d - dmin; c1 <- kmin; c2 <- k }
        if (.better(dmin, d)) { dmin <- d; kmin <- k }
      }
    }
    if (c1 < 0L || (c1 == l && c2 == r + 1L)) next
    cd <- if (c1 == l) argH2(l, c2, r, x0, par) else
      if (c2 == r + 1L) argH2(l, c1, r, x0, par) else
        argH3(l, c1, c2, r, x0, par)
    if (is.null(best) || .better(cd$score, best$score)) best <- cd
  }
  best
}
