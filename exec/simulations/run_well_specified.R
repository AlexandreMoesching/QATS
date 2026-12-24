# run_well_specified.R — Well-specified HMM simulation study.
#
# Compares Viterbi, PMAP, and QATS across a grid of (m, sigma, n, K) settings.
# Each task runs ONE simulation via the C++ compare_norm() function.
#
# Accuracy and run time are measured in two separate runs:
#   * "accuracy": all n_sim replications, in parallel. Times are not kept,
#     because parallel workers compete for cores, caches and memory
#     bandwidth (and, on Apple silicon, may run on efficiency cores).
#   * "timing": fewer replications, run one at a time on an otherwise idle
#     machine, each timed over n_rep repetitions (timing_reps(n)).
#
# QATS runs with the package default check = 256 (set check = 0 in
# run_well_specified() for the algorithm of the article).
#
# Usage:
#   cd exec/simulations
#   Rscript run_well_specified.R accuracy [cores]
#   Rscript run_well_specified.R timing
#
# Output:
#   data/well_specified_<mode>_<timestamp>.parquet

source("helpers.R")

run_well_specified <- function(mode    = c("accuracy", "timing"),
                               cores   = 7,
                               n_sim   = if (mode == "accuracy") 1e3 else 100,
                               d0      = 3,
                               n_seeds = 3,
                               rotate  = FALSE,
                               check   = 256) {
  mode <- match.arg(mode)
  design <- build_grid(
    m_vals     = c(2, 3, 5),
    sigma_vals = c(0.1, 1.0),
    n_powers   = 3:6,
    n_sim      = n_sim
  ) |>
    mutate(
      pp_offdiag = K / ((n - 1) * (m - 1)),
      pp_diag    = 1 - K / (n - 1),
      n_rep      = if (mode == "timing") timing_reps(n) else 1L
    )

  message(nrow(design), " tasks | ",
          n_distinct(design$m), " m values x ",
          n_distinct(design$sigma), " sigma values x ",
          n_distinct(design$n), " sequence lengths")

  if (mode == "timing") plan(sequential) else plan(multisession, workers = cores)
  on.exit({
    plan(sequential)
    close_stale_connections()
  })

  handlers(handler_progress(
    format = "[:bar] :percent | :current/:total | ETA :eta",
    clear = FALSE
  ))

  results <- with_progress({
    p <- progressor(steps = nrow(design))

    future_pmap_dfr(
      design,
      function(m, sigma, n, K, rep, pp_offdiag, pp_diag, n_rep) {
        Pi <- rep(1 / m, m)
        pp <- matrix(pp_offdiag, m, m)
        diag(pp) <- pp_diag

        res <- compare_norm(
          n, m, Pi, pp, 1:m, rep(sigma, m),
          d0, n_seeds, rotate, n_rep, n_sim = 1L, check = check
        )

        p()

        tibble(
          n = n, m = m, K = K, sigma = sigma, rep = rep, check = check,
          time_Viterbi = res$res_Vit[1, 1],
          l0_Viterbi   = res$res_Vit[1, 2],
          l1_Viterbi   = res$res_Vit[1, 3],
          l2_Viterbi   = res$res_Vit[1, 4],
          time_PMAP    = res$res_PMAP[1, 1],
          l0_PMAP      = res$res_PMAP[1, 2],
          l1_PMAP      = res$res_PMAP[1, 3],
          l2_PMAP      = res$res_PMAP[1, 4],
          time_QATS    = res$res_QATS[1, 1],
          l0_QATS      = res$res_QATS[1, 2],
          l1_QATS      = res$res_QATS[1, 3],
          l2_QATS      = res$res_QATS[1, 4]
        )
      },
      .options = furrr_options(seed = TRUE)
    )
  })

  dir.create("data", showWarnings = FALSE)
  if (mode == "accuracy") results <- select(results, -starts_with("time_"))
  file_out <- sprintf("data/well_specified_%s_%s.parquet", mode,
                       format(Sys.time(), "%Y%m%d_%H%M%S"))
  write_parquet(results, file_out)
  message("Saved ", nrow(results), " rows -> ", file_out)

  invisible(results)
}

args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1) args[1] else "accuracy"
if (length(args) >= 2) {
  run_well_specified(mode, cores = as.integer(args[2]))
} else {
  run_well_specified(mode)
}
