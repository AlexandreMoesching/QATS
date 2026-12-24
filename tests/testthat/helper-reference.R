# Reference implementations and data builders shared by the tests.

# Log-sum-exp of a numeric vector
lse <- function(v) {
  mx <- max(v)
  if (!is.finite(mx)) return(mx)
  mx + log(sum(exp(v - mx)))
}

# Posterior state probabilities P(X_k = i | Y) by a log-space forward-backward
# pass; returns an m x n matrix. Independent of the package's own recursions.
posterior_reference <- function(par) {
  n <- par$n; m <- par$m; qq <- par$qq; g <- par$g_mseq
  la <- lb <- matrix(-Inf, m, n)
  la[, 1] <- par$logPi + g[, 1]
  for (k in seq_len(n)[-1]) {
    for (i in seq_len(m)) la[i, k] <- lse(la[, k - 1] + qq[, i]) + g[i, k]
  }
  lb[, n] <- 0
  for (k in rev(seq_len(n - 1))) {
    for (i in seq_len(m)) lb[i, k] <- lse(qq[i, ] + g[, k + 1] + lb[, k + 1])
  }
  lp <- la + lb
  exp(sweep(lp, 2, apply(lp, 2, lse)))
}

# Data under Assumption 1 of the article (noiseless model): m = 2 states,
# symmetric transitions with jump probability eps, uniform initial law, and
# emissions f_i(y) = p_hit if y = i, 1 - p_hit otherwise, for y in {1, 2}.
# Scores then take values on a lattice, so ties are generic.
par_assumption1 <- function(yy, eps = 0.1, p_hit = 0.8) {
  n <- length(yy); m <- 2L
  pp <- matrix(c(1 - eps, eps, eps, 1 - eps), 2, 2)
  f  <- rbind(ifelse(yy == 1, p_hit, 1 - p_hit), ifelse(yy == 2, p_hit, 1 - p_hit))
  g  <- log(f)
  list(n = n, m = m, mseq = seq_len(m), Pi = c(0.5, 0.5), logPi = log(c(0.5, 0.5)),
       pp = pp, qq = log(pp), f_mseq = f, g_mseq = g,
       GG = t(apply(g, 1, cumsum)), yy = yy, xx = yy)
}

# The same noiseless model with dyadic scores (log f = -1 on a hit, -3 on a
# miss; log p = -1/8 to stay, -2 to jump). Every score is then a dyadic
# rational computed without rounding, so exact ties stay exact.
par_dyadic <- function(yy) {
  par <- par_assumption1(yy)
  g <- rbind(ifelse(yy == 1, -1, -3), ifelse(yy == 2, -1, -3))
  par$g_mseq <- g
  par$GG     <- t(apply(g, 1, cumsum))
  par$qq     <- matrix(c(-0.125, -2, -2, -0.125), 2)
  par$logPi  <- c(-1, -1)
  par
}

# Random piecewise-constant noiseless signal in {1, 2} with s segments
rand_signal <- function(n, s) {
  cuts <- sort(sample(2:n, s - 1))
  len  <- diff(c(1, cuts, n + 1))
  rep(rep_len(sample(1:2, 1) + 0:1, s) %% 2 + 1, len)
}

# Is k a local maximum of v on the index set dom (ties allowed)?
is_local_max <- function(v, k, dom) {
  nb <- intersect(c(k - 1, k + 1), dom)
  all(v[nb] <= v[k])
}

# Brute force over all m^n paths of a small model: the paths (rows of X), their
# log P(X = x, Y) and log P(X = x), and the log posterior and log prior
# marginals (m x n), all computed in log space.
brute_force_paths <- function(par) {
  n <- par$n; m <- par$m
  X <- as.matrix(expand.grid(rep(list(seq_len(m)), n)))
  lprior <- par$logPi[X[, 1]]
  for (k in seq_len(n)[-1]) lprior <- lprior + par$qq[cbind(X[, k - 1], X[, k])]
  ljoint <- lprior
  for (k in seq_len(n)) ljoint <- ljoint + par$g_mseq[cbind(X[, k], k)]
  lpy <- lse(ljoint)
  marg <- function(l) outer(seq_len(m), seq_len(n),
                            Vectorize(function(i, k) lse(l[X[, k] == i])))
  list(X = X, ljoint = ljoint, lprior = lprior,
       lpost = marg(ljoint) - lpy, lpmarg = marg(lprior))
}

# Generalized risk objective of Lember and Koloydenko (2014, eq. 18), to be
# maximised, for the paths in the rows of X; terms with a zero constant are
# left out.
G_objective <- function(bf, C, X = bf$X) {
  n <- ncol(X); obj <- rep(0, nrow(X))
  if (C[1] > 0) obj <- obj + C[1] * rowSums(matrix(bf$lpost[cbind(c(X), rep(seq_len(n), each = nrow(X)))], nrow(X)))
  if (C[2] > 0) obj <- obj + C[2] * bf$ljoint[match(apply(X, 1, paste, collapse = ","), apply(bf$X, 1, paste, collapse = ","))]
  if (C[3] > 0) obj <- obj + C[3] * rowSums(matrix(bf$lpmarg[cbind(c(X), rep(seq_len(n), each = nrow(X)))], nrow(X)))
  if (C[4] > 0) obj <- obj + C[4] * bf$lprior[match(apply(X, 1, paste, collapse = ","), apply(bf$X, 1, paste, collapse = ","))]
  obj
}
