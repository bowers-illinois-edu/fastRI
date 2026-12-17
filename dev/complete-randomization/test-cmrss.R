# Only the source of the null statistics changes. CMRSS still adds the
# scores, sorts the pooled sums and computes the p-value and limits.
cmrss_results <- function(batches = NULL) {
  methods <- list(wilcoxon, stephenson)
  z <- pairs[, 3]
  # The small offset keeps treated and control outcomes distinct at the
  # hundredth-unit steps used in the confidence-limit calculation.
  y <- 1:4 + 0.005 * z
  if (!is.null(batches)) {
    pieces <- lapply(batches, function(batch) {
      CMRSS:::null_stats_cre(4, 2, methods, Z.perm = batch)
    })
    pooled <- lapply(seq_along(methods), function(j) {
      sums <- lapply(pieces, function(piece) { piece[[j]]$stats })
      CMRSS:::whole_null(do.call(c, sums), pieces[[1]][[j]]$scores)
    })
    # The public interval function has no argument for precomputed sums.
    # Substitute them only for this call, without editing CMRSS.
    local_mocked_bindings(
      null_stats_cre = function(...) { pooled },
      .package = "CMRSS"
    )
  }
  supplied <- if (is.null(batches)) { pairs } else { NULL }
  list(
    sums = CMRSS:::null_stats_cre(4, 2, methods, Z.perm = supplied),
    combined = CMRSS::comb_null_dist_cre(4, 2, methods, supplied, nperm = 6),
    p = CMRSS::comb_p_val_cre(z, y, 4, 0, methods, supplied, nperm = 6),
    limits = CMRSS::com_conf_quant_larger_cre(
      z, y, methods, nperm = 6, Z.perm = supplied, alpha = 0.4, tol = 0.01
    )
  )
}

check_cmrss <- function(batches) {
  full <- cmrss_results()
  split <- cmrss_results(batches)
  for (j in 1:2) {
    expect_same_sums(split$sums[[j]]$stats, full$sums[[j]]$stats)
  }
  # The two rank sums equal to 5 have Stephenson sums 3 and 1. The smaller
  # tail shares are 3/6 and 4/6 respectively, even across a batch boundary.
  expect_equal(full$combined, c(6, 5, 3, 4, 2, 1) / 6)
  expect_identical(split$combined, full$combined)
  expect_equal(full$p, 3 / 6)
  expect_identical(split$p, full$p)
  expect_true(any(is.finite(full$limits)))
  expect_identical(split$limits, full$limits)
}

test_that("CMRSS can pool two hand-split batches before combining scores", {
  check_cmrss(list(pairs[, 1:3], pairs[, 4:6]))
  check_cmrss(list(pairs[, 1:5], pairs[, 6, drop = FALSE]))
})

test_that("CMRSS retains the joint null distribution with fastRI batches", {
  for (size in c(1L, 3L, 5L)) {
    check_cmrss(replay(pairs, size))
  }
})
