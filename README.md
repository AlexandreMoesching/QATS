
<!-- README.md is generated from README.Rmd. Please edit that file -->

# QATS

<!-- badges: start -->

<!-- badges: end -->

**QATS** (Quick Adaptive Ternary Segmentation) is an R package for
decoding hidden Markov models (HMMs) in polylogarithmic time in the
sequence length and quadratic time in the number of states.

Classical decoders like the Viterbi algorithm run in $O(nm^2)$ time,
which becomes a bottleneck for long sequences. Once the cumulative sums
of the log emission densities are available, QATS decodes a sequence
with $s$ segments in about $O(s\, m^2 \log n)$ operations, by combining
a divide-and-conquer strategy with an adaptive ternary segmentation
step. On long sequences with few change points this makes it much faster
than Viterbi (at $n = 10^6$, 70 to 140 times with a single change point
and 25 to 40 times with ten), with nearly the same decoded paths. When
the hidden state changes often, roughly more than once per five hundred
observations, Viterbi is faster (see the [scaling
study](#scaling-study)).

Before QATS accepts a stretch of the sequence as a single segment, it
looks for a short segment of another state on a grid of 256 points
(`check = 256`, the default). This recovers short segments that the
adaptive search alone can miss, for about 13% more run time in the
median setting of the scaling study below; `check = 0` gives the
algorithm of the article.

> Mösching, A., Li, H. and Munk, A. (2026). Quick Adaptive Ternary
> Segmentation: An Efficient Decoding Procedure for Hidden Markov
> Models. *Journal of Computational and Graphical Statistics*, 35(2),
> 865–879.
> [doi:10.1080/10618600.2025.2572328](https://doi.org/10.1080/10618600.2025.2572328)

The package also provides C++ implementations of the Viterbi algorithm,
pointwise MAP (PMAP), the generalized risk-based classifier of [Lember
and Koloydenko (2014)](https://jmlr.org/papers/v15/lember14a.html), and
the K-segmentation approach of [Titsias, Holmes and Yau
(2016)](https://doi.org/10.1080/01621459.2014.998762).

## Installation

Install from GitHub with:

``` r
# install.packages("devtools")
devtools::install_github("AlexandreMoesching/QATS")
```

## Quick start

``` r
library(QATS)
library(ggplot2)

theme_set(
  theme_minimal(base_size = 13) +
    theme(
      panel.grid.minor = element_blank(),
      plot.title = element_text(face = "bold", size = 14)
    )
)

set.seed(4)

# Model parameters
m <- 5                       # number of hidden states
mu <- 1:m                    # emission means
sigma <- rep(0.5, m)         # emission std devs
n <- 1e3 + 1                 # sequence length
K <- 7                       # expected number of change points

# Simulate an HMM
par <- sample.HMM(
  n = n, m = m, K = K,
  emi.dist = "normal",
  emi.param = list(mu = mu, sigma = sigma)
)
xx.0 <- par$xx
yy   <- par$yy

# Actual number of change points
sum(diff(xx.0) != 0)
#> [1] 8
```

`sample.HMM()` returns a parameter list containing the log-transition
matrix, log-initial distribution, emission (log-)densities, and their
cumulative sums. This list is passed directly to the decoding functions.

### Visualising the HMM

``` r
df <- data.frame(k = seq_len(n), y = yy, x = xx.0)

ggplot(df) +
  geom_point(aes(k, y), colour = "grey70", size = 0.3) +
  geom_step(aes(k, x), linewidth = 0.8) +
  scale_y_continuous(breaks = 1:m) +
  labs(x = expression(italic(k)), y = expression(italic(x[k] * " / " * y[k])))
```

<img src="man/figures/README-hmm-data-1.png" alt="" width="90%" />

### Decoding

``` r
vit  <- Viterbi.CPP(par)
pmap <- PMAP.CPP(par)
fit  <- qats(par)
fit
#> QATS decoding of 1001 observations with 5 states
#>   segments:       8 (7 change points)
#>   log-likelihood: -802.8333
#>   time:           0.0686 ms (cpp)
```

``` r
df_paths <- data.frame(
  k = rep(seq_len(n), 3),
  x = c(xx.0, vit$xx, fit$path),
  Method = factor(
    rep(c("Truth", "Viterbi", "QATS"), each = n),
    levels = c("Truth", "Viterbi", "QATS")
  )
)

ggplot(df_paths, aes(k, x, colour = Method, linewidth = Method)) +
  geom_step() +
  scale_colour_manual(values = c("Truth" = "black", "Viterbi" = "#3182bd", "QATS" = "#e34a33")) +
  scale_linewidth_manual(values = c("Truth" = 1, "Viterbi" = 0.6, "QATS" = 0.6)) +
  scale_y_continuous(breaks = 1:m) +
  labs(x = expression(italic(k)), y = expression(italic(x[k])))
```

<img src="man/figures/README-decode-plot-1.png" alt="" width="90%" />

All three decoders agree on this example:

``` r
c(Viterbi = sum(xx.0 != vit$xx),
  PMAP    = sum(xx.0 != pmap$xx),
  QATS    = sum(xx.0 != fit$path))
#> Viterbi    PMAP    QATS 
#>       8       8       8
```

## Benchmark: all decoders on a long sequence

The advantage of QATS becomes clear on longer sequences. Below, we
decode a sequence of length $n = 10^6$ and compare runtime and accuracy.

``` r
n <- 1e6 + 1

par <- sample.HMM(
  n = n, m = m, K = K,
  emi.dist = "normal",
  emi.param = list(mu = mu, sigma = sigma)
)
xx.0 <- par$xx

# Collect results into a data frame
run <- function(name, xx_hat, time_s) {
  data.frame(
    Method    = name,
    time      = time_s,
    l0        = lp_norm(xx.0, xx_hat, 0),
    l1        = lp_norm(xx.0, xx_hat, 1),
    l2        = lp_norm(xx.0, xx_hat, 2),
    V_measure = V_measure(xx.0, xx_hat)
  )
}

results <- rbind(
  {r <- Viterbi.CPP(par);       run("Viterbi",  r$xx, r$time)},
  {r <- PMAP.CPP(par);          run("PMAP",     r$xx, r$time)},
  {r <- G_classifier.CPP(par, 0, 1, 0, 1);
                                 run("gViterbi", r$xx, as.numeric(r$time))},
  {r <- qats(par);              run("QATS",     r$path, r$time)}
)

# K-segmentation (returns K_max paths)
K_max <- 11
r <- K_segmentation.CPP(par, K_max)
for (s in seq_len(K_max)) {
  results <- rbind(results, run(
    paste0("K-seg (", s, ")"),
    r$xx[s, ],
    as.numeric(r$time)
  ))
}

results$Method <- factor(results$Method, levels = results$Method)
```

### Runtime

``` r
# Highlight the main methods (not individual K-seg variants)
main <- results[!grepl("^K-seg \\(", results$Method) | results$Method == "K-seg (11)", ]
main$Method <- droplevels(main$Method)
levels(main$Method)[levels(main$Method) == "K-seg (11)"] <- "K-seg"

ggplot(main, aes(Method, 1e3 * time)) +
  geom_col(fill = "#3182bd", width = 0.6) +
  geom_text(aes(label = paste(signif(1e3 * time, 2), "ms")),
            vjust = -0.4, size = 3.5) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.15))) +
  labs(x = NULL, y = "Time (milliseconds)",
       title = expression("Runtime comparison," ~ n == 10^6)) +
  theme(panel.grid.major.x = element_blank())
```

<img src="man/figures/README-bench-time-1.png" alt="" width="90%" />

### Accuracy

``` r
# Reshape to long format for faceted display
acc_long <- data.frame(
  Method = rep(results$Method, 4),
  Metric = rep(c("V-Measure", "l0 (error rate)", "l1", "l2"),
               each = nrow(results)),
  Value  = c(results$V_measure, results$l0, results$l1, results$l2)
)
acc_long$Metric <- factor(acc_long$Metric,
                          levels = c("V-Measure", "l0 (error rate)", "l1", "l2"))

ggplot(acc_long, aes(Method, Value)) +
  geom_col(fill = "#2ca25f", width = 0.6) +
  facet_wrap(~ Metric, scales = "free_y", nrow = 2) +
  labs(x = NULL, y = NULL,
       title = expression("Accuracy comparison," ~ n == 10^6)) +
  theme(panel.grid.major.x = element_blank(),
        axis.text.x = element_text(angle = 45, hjust = 1))
```

<img src="man/figures/README-bench-accuracy-1.png" alt="" width="90%" />

On this sequence, which has few change points, QATS is about as accurate
as Viterbi and much faster.

## Scaling study

The single-sequence benchmark above shows one realisation. To see how
the speed advantage scales across sequence lengths, change-point
densities and numbers of states, we ran every combination of
$m \in \{2, 3, 5\}$, $\sigma \in \{0.1, 1.0\}$,
$n \in \{10^3+1, \dots, 10^6+1\}$ and
$K \in \{1, 2, 5\} \times 10^{0..7}$ (with $K < n / 50$), with emission
means $1, \dots, m$ and the default `check = 256`. Accuracy and run time
come from two separate runs: 1000 replications per setting for accuracy,
run in parallel, and 100 replications per setting for run time, each
timed alone on an otherwise idle machine. (The speed-ups shown in
version 1.4 of this README came from a run timed on parallel workers;
they were about ten times larger, mostly because Viterbi was recorded
about 20 times slower than it runs alone.) The full study is
reproducible from `exec/simulations/run_well_specified.R`.

``` r
ggplot(sim, aes(x = p, y = ratio_q50,
                colour = factor(m), fill = factor(m),
                group = interaction(m, n_lab))) +
  geom_hline(yintercept = 1, colour = "grey50", linetype = "dashed") +
  geom_line(linewidth = 0.7) +
  geom_point(size = 1.2) +
  scale_x_log10(
    breaks = 10^(-6:0),
    labels = scales::label_log()
  ) +
  scale_y_log10(
    breaks = 10^(0:3),
    labels = scales::label_log()
  ) +
  facet_grid(sigma_lab ~ n_lab, labeller = label_parsed) +
  labs(
    x = "Change-point density p = K / (n - 1)",
    y = "Median speed ratio: t(Viterbi) / t(QATS)",
    colour = "m", fill = "m",
    title = "QATS vs Viterbi runtime across the parameter grid",
    subtitle = paste0("Above the dashed line: QATS is faster. ", n_rep_timing,
                      " replications per cell, timed one at a time.")
  ) +
  theme(
    legend.position = "bottom",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )
```

<img src="man/figures/README-scaling-plot-1.png" alt="" width="90%" />

The speed advantage grows with the sequence length $n$ and is largest
when change points are sparse (small $p$). At $n = 10^6 + 1$ with a
single expected change point, QATS is 73 to 138 times faster than
Viterbi. The cost of Viterbi does not depend on the number of change
points, while that of QATS grows with it, so Viterbi is faster when
changes are frequent: QATS is faster in 131 of the 228 settings, and
slower in all settings with $p \geq 5 \times 10^{-3}$.

QATS is nearly as accurate as Viterbi: over the 228 settings, its
misclassification rate exceeds Viterbi’s by 0.0017 percentage points in
the median setting and by at most 0.45. Without the grid check
(`check = 0`, the algorithm of the article), the excess is 0.11
percentage points in the median setting and at most 0.72, mostly from
short segments that the adaptive search misses even in nearly noiseless
data.

## Step-by-step visualisation of QATS

For small sequences ($n < 10^3$), `QATS.display()` provides an
interactive visualisation of each recursive step:

``` r
set.seed(1234)
n <- 3e2 + 1
par <- sample.HMM(
  n = n, m = m, K = K,
  emi.dist = "normal",
  emi.param = list(mu = mu, sigma = sigma)
)
res.Vit <- Viterbi.CPP(par)
res.QATS <- QATS.display(par$xx, res.Vit$xx, par)
```

## Homogeneity assumption

QATS targets the homogeneous HMM decoding problem: the transition matrix
$\boldsymbol{p}$ is fixed over time. However, the emission distributions
may vary freely across time steps – the implementation only requires
cumulative sums of the log-emission densities.

For a fully non-homogeneous HMM where $\boldsymbol{p}^{(k)}$ changes
with $k$, the same algorithm applies if one also precomputes the
cumulative sums of the diagonal log-transition probabilities
$\log p^{(k)}_{ii}$ (another $m \times n$ matrix); the decoding cost is
then unchanged. This is not implemented in the package.

## Citation

If you use QATS in your research, please cite:

    @article{moesching2026qats,
      author  = {M{\"o}sching, Alexandre and Li, Housen and Munk, Axel},
      title   = {Quick Adaptive Ternary Segmentation: An Efficient Decoding Procedure
                 for Hidden {Markov} Models},
      journal = {Journal of Computational and Graphical Statistics},
      volume  = {35},
      number  = {2},
      pages   = {865--879},
      year    = {2026},
      doi     = {10.1080/10618600.2025.2572328}
    }
