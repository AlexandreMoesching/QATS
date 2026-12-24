# QATS 1.5.0

## New interface

* `qats()` is the new entry point. It returns an object of class `"qats"`
  with the segments of the decoded path, the path itself (optional), its
  log-likelihood, the number of zero-probability factors, the number of
  windows examined and the run time, with `print()`, `summary()`, `plot()`
  and `as.integer()` methods. `engine = "R"` runs the reference
  implementation of the same algorithm.
* `hmm_par()` builds a model from any matrix of log emission densities, for
  emission distributions other than those of `set.par()`.
* `citation("QATS")` gives the JCGS reference.

## A grid check, on by default, and an optional pairwise search

* `check = G` (in `qats()`, `QATS.CPP()` and the simulation drivers):
  before a window is accepted as constant, look for a segment of another
  state on a grid of G points, using the largest increase of the cumulative
  log-likelihood ratio (O(m G + m^3) per window). It recovers short segments
  that the optimistic search misses, even in nearly noiseless data. The
  default is `check = 256`: on the 228 settings of the README's simulation
  design (1000 data sets each), it never increased the log-likelihood
  shortfall to Viterbi and reduced it by a median factor of 88 per setting,
  for 13% more run time in the median setting (36% at most). With the
  check, QATS misclassifies 0.0017 percentage points more than Viterbi in
  the median setting (0.11 without it). `check = 0` gives the algorithm of
  the article. The check also runs for models with
  zero probabilities, with scores that count zero factors (compared
  lexicographically); a value at least the length of the sequence checks
  every point.
* `pairwise = TRUE`: the search for two segments runs one optimistic search
  per ordered pair of states, whose searched function has fewer local
  maxima. Same order of cost. Experimental and off by default: its
  behaviour may change in a later version.

## Faster C++ core

* One templated implementation of the scores, the optimistic search and the
  segmentation replaces the four copies of the previous version.
* The best three-segment path for given change points is found in
  O(m^2) operations instead of O(m^3) (for m >= 4).
* Pending windows are kept on a stack and the log-likelihood is accumulated
  from the accepted segments, so a decoding takes O(s m^2 log n) operations
  for s segments; the path is only expanded on request.
* The model is read in place from R memory, without copies.
* The probes of the optimistic searches compute only the value of the best
  split, with plain comparisons and in O(m^2) operations also for m <= 3;
  the point a search returns is evaluated again with its states. This makes
  decoding 1.15 (m = 2) to 2.8 (m = 10) times faster, with the same paths.
* On identical data, decoding returns the same paths as 1.4 and is 9 times
  faster for m = 10, 2.9 times faster for m = 5, 1.3 times faster for
  m = 3, and as fast for m = 2.

## Simulation study

* `exec/simulations/run_well_specified.R` measures accuracy (1000
  replications, in parallel) and run time (100 replications, one at a time)
  in separate runs; the README's scaling study was rerun this way, with the
  default `check = 256`. QATS is 73-138 times faster than Viterbi at
  n = 1e6 with one expected change point (25-41 times with ten), and slower than Viterbi when changes are more frequent than about
  one in five hundred observations. The speed-ups shown by the 1.4 README
  (above 1000 in the sparsest settings) were about ten times too large: that
  run recorded Viterbi about 20 times slower than it runs alone.

## Zero probabilities and input checks

* Zero emission densities (`-Inf` in `g_mseq`) and zero transition
  probabilities (`-Inf` in `qq`) are handled as in Section 2.3 of the paper:
  scores count the zero factors first. QATS previously stalled or returned
  paths of probability zero in these cases.
* Models are validated: dimensions, `NA`/`NaN`/`+Inf` values, all-zero
  initial distributions, and initial partitions (`opts$SS`, `init`).

## Bug fixes

* Timings with `n.rep > 1` (in `QATS.CPP()` and the simulation drivers)
  restarted from the finished partition, so they underestimated the run time
  of QATS. Each repetition now starts from scratch.
* `lp_norm()` and its C++ counterpart divided the p-norm by n instead of
  n^(1/p): for `p = 2` they returned sqrt(sum of squared differences) / n,
  which shrinks like 1 / sqrt(n). They now return the mean
  (mean |x - y|^p)^(1/p); `p = 0` and `p = 1` are unchanged.
* `G_classifier.CPP()` and `G_classifier.R()` used the wrong column in the
  backward pass.
* `PMAP.CPP()`, and the G-classifier with `C1 > 0`, computed the posterior
  from emission densities. At an observation far from the mean of every
  state all densities underflow to 0, and the rest of the path was then
  wrong: with two outliers in sequences of length 10001, PMAP was wrong at
  up to 9983 points. Both now start from the log densities. PMAP scales the
  densities at each time so that the largest is 1, and recomputes the
  posterior in log space whenever a normaliser is too small to be trusted;
  the G-classifier computes the posterior marginals in log space. Results on
  data without such observations are unchanged, and PMAP runs at the same
  speed. Observations of probability zero under the model now give an
  error.
* In the G-classifier, a constant equal to 0 multiplied its term also where
  the term was -Inf, which gives NaN: for instance, pointwise MAP
  (`C1 = 1, C2 = 0`) failed for models with zero transition probabilities.
  A term whose constant is 0 is now left out, as in the definition of
  Lember and Koloydenko (2014), and the constants are checked
  (non-negative, not all zero).
* The final scan of the optimistic search could return a point worse than
  the one it started from; ties are now broken consistently in R and C++,
  with the same relative tolerance.
* `K_segmentation.*()` returned uninitialised values when some K could not
  be reached; the sampler could return state m + 1 because of rounding.

## Other changes

* ggplot2 moved to Suggests; it is only needed for the diagnostic plots.
* Internal functions (`HD_wrap()`, `argHD_wrap()`, `QATS_timer_cpp()`) were
  removed. `argH1()`--`argH3()`, `display.vec()`, `display.mat()` and the
  simulation drivers remain exported but are documented as internal.
* Tests now cover the bug fixes, the C++ and R implementations against each
  other and against brute force (for QATS, PMAP and the G-classifier), zero
  probabilities, and the new interface.
  GitHub Actions run `R CMD check` on macOS, Windows and Linux, plus builds
  with C++ assertions and with AddressSanitizer.
