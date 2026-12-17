# Standalone tests for the proposed comparison. Run from fastRI with
# CMRSS 0.2.26 and HiGHS in an isolated library. No namespace edits.
library(testthat)
source("dev/cmrss-benchmark/observe-blocked.R")

# Two pairs, one of three and two of four. Interleaving the units and
# changing the order of the levels exposes a mix-up between block and row order.
block <- factor(c("p", "q", "b", "a", "p", "q", "b", "a", "b", "a", "a"),
                levels = c("a", "b", "p", "q"))
y <- c(1, 8, 2, 3, 9, 4, 5, 6, 10, 7, 11)
z <- as.integer(seq_along(y) %in% c(5, 6, 9, 10, 11))
nb <- c(4, 3, 2, 2)
poly <- CMRSS:::polynomial_methods(c(2, 3), nb)
steph <- CMRSS:::stephenson_methods(c(2, 3), nb)
# CMRSS uses poly_strata_sd() for method 2. Stephenson has no degree r.
cases <- list(list(scores = poly, method = 1L),
              list(scores = poly, method = 2L),
              list(scores = steph, method = 1L))

# Enumerate the 2 * 2 * 3 * 6 assignments independently of both samplers.
four <- combn(c(4, 8, 10, 11), 2)
choices <- expand.grid(p = c(1, 5), q = c(2, 6), b = c(3, 7, 9), a = 1:6)
A <- vapply(seq_len(nrow(choices)), function(i) {
  r <- choices[i, ]
  as.integer(seq_along(z) %in% c(r$p, r$q, r$b, four[, r$a]))
}, integer(length(z)))

# Use CMRSS to score every supplied column at once. Its default weights
# are the treated counts, which change when we exchange the two labels.
reference_null <- function(Z, strata, case, draws) {
  score <- if (case$method == 1L) {
    CMRSS:::com_null_dist_block
  } else {
    CMRSS:::com_null_dist_block_stratum
  }
  weight <- CMRSS::summary_block(Z, strata)$mb
  score(Z, strata, case$scores, weight = weight, Z.perm = draws)
}

check_side <- function(got, Z, Y, case, k, test_draws, limit_draws) {
  ref <- reference_null(Z, block, case, test_draws)
  ref_limits <- reference_null(Z, block, case, limit_draws)
  expect_equal(got$test.null, ref, tolerance = 1e-12)
  expect_equal(got$limit.null, ref_limits, tolerance = 1e-12)

  # k indexes all effects. pval_comb_block counts only the treated effects.
  test <- CMRSS::pval_comb_block(
    Z, Y, k = k - sum(1 - Z), c = 0, block = block,
    methods.list.all = case$scores, stat.null = ref,
    opt.method = "ILP_highs", comb.method = case$method
  )
  expect_true(all(is.finite(test)))
  expect_equal(got$test, test, tolerance = 0)
  # CMRSS counts draws at the threshold, including equal values that
  # differ in the last digits between the solver and the matrix product.
  t <- test[["test.stat"]]
  cutoff <- t - 1e-9 * max(1, abs(t))
  expect_identical(got$test.null >= cutoff, ref >= cutoff)
  expect_equal(got$test[["p.value"]], sum(ref >= cutoff) / length(ref),
               tolerance = 0)
  if (k == length(Z)) {
    expect_true(any(abs(ref - t) <= 1e-9 * max(1, abs(t))))
    expect_true(any(ref < cutoff))
  }

  # Use the original Z.perm interface for the limits, independently of
  # the candidate's calculation of the critical value from each batch.
  lower <- CMRSS::com_block_conf_quant_larger(
    Z, Y, block, set = "treat", methods.list.all = case$scores,
    opt.method = "ILP_highs", comb.method = case$method,
    Z.perm = limit_draws, alpha = 0.05, tol = 0.01
  )
  expect_length(lower, sum(Z))
  expect_false(anyNA(lower))
  expect_true(any(is.finite(lower)))
  expect_identical(got$lower, lower)
  list(p = test[["p.value"]], lower = lower)
}

check_both <- function(fit, case, k, draws) {
  tr <- check_side(fit$treat, z, y, case, k, draws[[1]], draws[[3]])
  co <- check_side(fit$control, 1 - z, -y, case, k, draws[[2]], draws[[4]])
  # Comparing the pooled result alone would miss swapped limits or
  # a wrong p-value on the side with the larger p-value.
  expect_equal(fit$p.value, min(1, 2 * min(tr$p, co$p)), tolerance = 0)
  expect_identical(fit$lower, sort(c(tr$lower, co$lower)))
}

test_that("replay preserves ties, complements and every simultaneous limit", {
  expect_equal(ncol(unique(A, MARGIN = 2)), 72L)
  for (case in cases) {
    set.seed(181)
    before <- .Random.seed
    # A supplied matrix overrides nperm. The final batch has one column.
    candidate <- observe()
    fit <- candidate$blocked_analysis(
      z, y, block, case$scores, case$method, k = length(z), c = 0,
      alpha = 0.1, tol = 0.01, nperm = 10000L, batch_size = 71L,
      sampler = "cpp_pairs", Z.perm = A
    )
    expect_null(candidate$used)
    expect_identical(.Random.seed, before)
    check_both(fit, case, length(z), list(A, 1 - A, A, 1 - A))
    all_limits <- CMRSS::com_block_conf_quant_larger(
      z, y, block, set = "all", methods.list.all = case$scores,
      opt.method = "ILP_highs", comb.method = case$method,
      Z.perm = A, alpha = 0.1, tol = 0.01
    )
    expect_identical(fit$lower, all_limits)
  }
})

test_that("four pairs give an upper tail of 5/16 on each side", {
  # Three treated units have the higher outcome in their pair. We can
  # fall short of four wins in any one of four pairs, or win all four.
  pairs <- factor(rep(1:4, each = 2))
  Z <- c(0L, 1L, 0L, 1L, 0L, 1L, 1L, 0L)
  flips <- as.matrix(expand.grid(rep(list(0:1), 4)))
  draws <- rbind(t(flips), 1L - t(flips))[c(1, 5, 2, 6, 3, 7, 4, 8), ]
  scores <- CMRSS:::polynomial_methods(c(2, 3), rep(2, 4))
  for (method in 1:2) {
    candidate <- observe()
    fit <- candidate$blocked_analysis(
      Z, 1:8, pairs, scores, method, k = 8, c = 0, alpha = 0.1,
      tol = 0.01, nperm = 16L, batch_size = 3L, sampler = "cpp_pairs",
      Z.perm = unname(draws)
    )
    expect_identical(fit$treat$test[["p.value"]], 5 / 16)
    expect_identical(fit$control$test[["p.value"]], 5 / 16)
    expect_identical(fit$p.value, 10 / 16)

    # When the last pair ties, CMRSS gives the higher rank to the
    # second row even after reversing the signs of the outcomes.
    # The relabeled group now wins all four pairs.
    warnings <- new.env()
    tied <- withCallingHandlers(
      candidate$blocked_analysis(
        Z, c(1:7, 7), pairs, scores, method, k = 8, c = 0, alpha = 0.1,
        tol = 0.01, nperm = 16L, batch_size = 3L, sampler = "cpp_pairs",
        Z.perm = unname(draws)
      ),
      cmrss_ties_warning = function(w) {
        warnings$tied <- TRUE
        invokeRestart("muffleWarning")
      }
    )
    expect_true(warnings$tied)
    # The minimum possible p-value is 1/16, above 0.05 per side.
    expect_identical(fit$lower, rep(-Inf, 8))
    expect_identical(tied$lower, rep(-Inf, 8))
    expect_identical(tied$treat$test[["p.value"]], 5 / 16)
    expect_identical(tied$control$test[["p.value"]], 1 / 16)
    expect_identical(tied$p.value, 2 / 16)
  }
})

# Only the reference calculation holds all 10,000 columns for scoring.
reference_draws <- function(Z, strata, sampler) {
  draw <- fastRI::blocked_randomization_batches(
    Z, strata, 10000L, batch_size = 3333L, storage = "integer", sampler = sampler
  )
  draws <- cbind(draw(), draw(), draw(), draw())
  expect_null(draw())
  expect_equal(ncol(draws), 10000L)
  for (units in split(seq_along(Z), strata)) {
    expect_true(all(colSums(draws[units, , drop = FALSE]) == sum(Z[units])))
  }
  draws
}

test_that("fresh tests and limits use four separate sets of 10,000 draws", {
  # Follow cmrss() in drawing first for the two tests, then for each
  # set of limits. Testing k = n - 1 allows one effect above zero.
  for (case in cases) {
    set.seed(182)
    draws <- lapply(list(z, 1 - z, z, 1 - z), function(Z) {
      reference_draws(Z, block, "cpp_pairs")
    })
    after <- .Random.seed
    set.seed(182)
    candidate <- observe()
    fit <- candidate$blocked_analysis(
      z, y, block, case$scores, case$method, k = 10, c = 0,
      alpha = 0.1, tol = 0.01, nperm = 10000L, batch_size = 3333L,
      sampler = "cpp_pairs"
    )
    expect_identical(.Random.seed, after)
    expect_equal(candidate$labels, list(z, 1 - z, z, 1 - z))
    expect_identical(candidate$used, rep("cpp_pairs", 4))
    expect_equal(candidate$widths, rep(c(3333, 3333, 3333, 1), 4))
    expect_identical(candidate$scored, candidate$widths)
    expect_identical(candidate$steps, rep(c("draw", "score"), 16))
    check_both(fit, case, 10, draws)
  }
})

test_that("the timed function draws integer batches with and without pairs", {
  for (sampler in c("cpp_pairs", "cpp")) {
    # 31 pairs require more than one group of 30 flips. The other two
    # blocks treat 10 of 100 and 90 of 100, respectively.
    np <- if (sampler == "cpp_pairs") { 31L } else { 0L }
    sizes <- c(rep(2L, np), 100L, 100L)
    strata <- factor(rep(seq_along(sizes), sizes))
    Z <- c(rep(0:1, np), rep(0:1, c(90, 10)), rep(0:1, c(10, 90)))
    case <- list(scores = CMRSS:::polynomial_methods(c(2, 3), sizes), method = 1L)
    set.seed(183)
    draws <- reference_draws(Z, strata, sampler)
    after <- .Random.seed
    scope <- observe()
    set.seed(183)
    null <- scope$blocked_null(Z, strata, case$scores, case$method,
                               nperm = 10000L, batch_size = 3333L, sampler = sampler)
    expect_identical(.Random.seed, after)
    expect_identical(scope$used, sampler)
    expect_equal(scope$widths, c(3333, 3333, 3333, 1))
    expect_identical(scope$scored, scope$widths)
    expect_identical(scope$steps, rep(c("draw", "score"), 4))
    expect_equal(null, reference_null(Z, strata, case, draws), tolerance = 1e-12)
  }
})

test_that("the timing baseline reproduces the unmodified CMRSS calls", {
  # For this design CMRSS draws all 10,000 assignments in one batch.
  # Each sampler must reproduce its own seeded result.
  for (case in cases) {
    native_test <- function(Z, Y) {
      CMRSS::pval_comb_block(
        Z, Y, k = sum(Z) - 1, c = 0, block = block, methods.list.all = case$scores,
        null.max = 10000L, opt.method = "ILP_highs", comb.method = case$method
      )
    }
    set.seed(184)
    tr <- native_test(z, y)
    co <- native_test(1 - z, -y)
    native_limits <- function(set) {
      CMRSS::com_block_conf_quant_larger(
        z, y, block, set = set, methods.list.all = case$scores,
        opt.method = "ILP_highs", comb.method = case$method,
        null.max = 10000L, alpha = 0.05, tol = 0.01
      )
    }
    lt <- native_limits("treat")
    lc <- native_limits("control")
    after <- .Random.seed
    set.seed(184)
    candidate <- observe()
    fit <- candidate$blocked_analysis(
      z, y, block, case$scores, case$method, k = 10, c = 0,
      alpha = 0.1, tol = 0.01, nperm = 10000L, batch_size = 10000L,
      sampler = "CMRSS"
    )
    expect_identical(.Random.seed, after)
    expect_identical(fit$treat$test, tr)
    expect_identical(fit$control$test, co)
    expect_identical(fit$p.value, min(1, 2 * min(tr[1], co[1])))
    expect_null(candidate$used)
    expect_identical(fit$treat$lower, lt)
    expect_identical(fit$control$lower, lc)
    expect_identical(fit$lower, sort(c(lt, lc)))
  }
})

test_that("the limits use their own draws even when the tests used all 72", {
  # For the limits alone repeat the highest ranks in every block.
  # Then every lower limit is unbounded. With all 72 draws we expect
  # a finite limit on each side, so reusing those draws would fail.
  for (case in cases) {
    scope <- observe()
    top <- A[, rep(72L, 72L)]
    other_top <- 1L - A[, rep(1L, 72L)]
    sets <- list(A, 1L - A, top, other_top)
    i <- 0L
    scope$draw_blocks <- function(treatment, strata, nperm, batch_size, ...) {
      i <<- i + 1L
      fastRI::assignment_batches(sets[[i]], batch_size)
    }
    fit <- scope$blocked_analysis(
      z, y, block, case$scores, case$method, k = 11, c = 0, alpha = 0.1, tol = 0.01,
      nperm = 72L, batch_size = 17L, sampler = "cpp_pairs"
    )
    expect_identical(i, 4L)
    expect_equal(fit$treat$test.null, reference_null(z, block, case, A))
    expect_equal(fit$control$test.null, reference_null(1 - z, block, case, 1L - A))
    expect_identical(fit$lower, rep(-Inf, 11))
  }
})
