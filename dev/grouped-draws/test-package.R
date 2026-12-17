# Run against a temporary instrumented installation only. Count calls
# at the actual planner and pool restoration sites. Each batch below
# contains 11 assignments so we can distinguish planning once per draw.
library(fastRI)
library(testthat)
counts <- function() { .Call(fastRI:::C_group_counts_and_reset) }
test_that("planning and restoration occur only when needed", {
  for (method in c("cpp", "cpp_auto", "cpp_smaller", "cpp_rule", "cpp_grouped")) {
    sizes <- c(2, 56, 58, 100, 820, 4000, 4000, 32769, 70000)
    treated <- c(1, 4, 29, 0, 816, 100, 101, 2, 5)
    block <- rep(seq_along(sizes), sizes)
    z <- sequence(sizes) <= treated[block]
    set.seed(962)
    counts()
    draw <- blocked_randomization_batches(z, block, 11, 11, "integer", method)
    G <- draw()
    plans <- if (method == "cpp_grouped") { 3L } else { 0L }
    expect_identical(counts(), c(plans = plans, restored = 0L))
    set.seed(962)
    sums <- sample_rank_sums(seq_along(z), z, 11, block, method)
    # Restore 100/4000, 2/32769 and 5/70000 on every draw.
    restores <- if (method %in% c("cpp_smaller", "cpp_grouped")) { 33L } else { 0L }
    expect_identical(counts(), c(plans = plans, restored = restores))
    expect_identical(sums, crossprod(G, seq_along(z)))
  }
})
