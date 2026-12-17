# Run from the fastperm root. These tests use the sibling RItools
# checkout, so they belong with the benchmark, outside package checks.
ri <- new.env()
sys.source("../RItools/R/utils.R", envir = ri)
sys.source("../RItools/R/sigma_x_test.R", envir = ri)

check_full_test <- function(run_test) {
  # In three pairs the first member contributes +/-1, +/-2 or +/-4
  # according to treatment. With identity covariance the observed
  # statistic is (-1 + 2 + 4)^2 = 25. Equal scores belong in the tail.
  pair <- factor(rep(1:3, 2))
  x <- matrix(c(2, 4, 8, 0, 0, 0))
  z <- c(0, 1, 1, 1, 0, 0)
  set.seed(901)
  result <- run_test(x, pair, z, sigma_x = diag(1), null = "simulate",
                     n_simulate = 37)
  stopifnot(result$statistic == 25,
            length(result$null_draws) == 37,
            all(result$null_draws %in% c(1, 9, 25, 49)),
            sum(result$null_draws == 25) == 6,
            sum(result$null_draws > 25) == 8,
            result$p.value == (6 + 8 + 1) / (37 + 1))

  # The largest 25 values in each block are treated. No simulated
  # assignment in these 19 draws ties the maximum. Adding the observed
  # assignment once gives 1 / 20, exactly the 0.05 cutoff.
  block <- factor(rep(1:4, 50))
  z <- rep(c(1, 0), each = 100)
  set.seed(904)
  extreme <- run_test(matrix(z), block, z, sigma_x = diag(1),
                      null = "simulate", n_simulate = 19)
  stopifnot(extreme$statistic == 50^2, length(extreme$null_draws) == 19,
            all(extreme$null_draws < extreme$statistic), extreme$p.value == 0.05)

  # Compare every score with RItools on interleaved blocks of 50.
  # Floating-point summation can differ, but every tail decision must agree.
  set.seed(902)
  X <- matrix(rnorm(200 * 5), nrow = 200)
  set.seed(903)
  expected <- ri$sigma_x_test(X, block, z, null = "simulate", n_simulate = 37)
  state <- .GlobalEnv$.Random.seed
  set.seed(903)
  actual <- run_test(X, block, z, null = "simulate", n_simulate = 37)
  stopifnot(identical(.GlobalEnv$.Random.seed, state),
            identical(actual$statistic, expected$statistic),
            isTRUE(all.equal(actual$null_draws, expected$null_draws,
                             tolerance = 1e-10)),
            identical(actual$null_draws >= actual$statistic,
                      expected$null_draws >= expected$statistic),
            identical(actual$p.value, expected$p.value))
}

check_full_test(ri$sigma_x_test)
cat("RItools reference checks passed\n")
if (!("--reference-only" %in% commandArgs(trailingOnly = TRUE))) {
  source("dev/block-benchmark/full.R")
  # Include a single column, a short last batch and one full batch.
  for (size in c(1L, 8L, 37L)) {
    check_full_test(batched_sigma_x_test(ri, batch_size = size))
  }
}
