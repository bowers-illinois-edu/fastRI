# From fastperm, use Rscript --vanilla dev/batch-benchmark/test-combined.R.
# Only these development tests depend on the local downstream packages.
library(testthat)
if (!("--installed" %in% commandArgs(TRUE))) {
  for (path in c("../RIQITE", "../CMRSS_jake", "../riposte", ".")) {
    pkgload::load_all(path, export_all = FALSE, helpers = FALSE)
  }
}

test_that("CMRSS gets the same joint null distribution and combined p-value", {
  # Use the observed ranks from CMRSS's large Stephenson score example.
  # Compare on the actual 1,000 sampled assignments, since their empirical
  # distribution can differ from the distribution over all 4,950 pairs.
  y <- 1:100
  z <- as.numeric(y %in% c(31, 100))
  methods <- list(list(name = "Wilcoxon", scale = FALSE),
                  list(name = "Stephenson", s = 30, scale = FALSE))
  B <- 1000L
  set.seed(209)
  draw <- fastRI::complete_randomization_batches(100, 2, B, sampler = "cpp")
  Z <- draw()
  reference <- CMRSS:::null_stats_cre(100, 2, methods, B, Z.perm = Z)
  expected <- CMRSS::comb_p_val_cre(z, y, 100, 0, methods, Z.perm = Z, nperm = B)
  # CMRSS's independent reference uses gmp to compare arbitrarily large
  # integers. Neither calculation should append the observed assignment.
  source("../CMRSS_jake/tests/testthat/helper-gmp-reference.R", local = TRUE)
  count <- ref_combined_count(z, y, 100, 0, methods, Z.perm = Z)
  expect_equal(expected, count / B, tolerance = 0)

  # Sum every part on the same draw. RIQITE carries the digits of each
  # score separately before CMRSS compares or orders any sums.
  scores <- lapply(methods, function(method) {
    CMRSS:::whole_rank_score(100, method)
  })
  expect_gt(ncol(scores[[2]]), 1)
  parts <- do.call(cbind, lapply(scores, unclass))
  set.seed(209)
  sums <- fastRI:::sample_rank_sums(parts, z, B)
  group <- rep(seq_along(scores), vapply(scores, ncol, integer(1)))
  null <- lapply(seq_along(scores), function(j) {
    digits <- sums[, group == j, drop = FALSE]
    stats <- RIQITE:::new_whole(RIQITE:::whole_carry(digits))
    CMRSS:::whole_null(stats, scores[[j]])
  })
  expect_identical(null, reference)
  actual <- CMRSS::comb_p_val_cre(z, y, 100, 0, methods,
                                 stat.null.mult = null, nperm = B)
  expect_identical(actual, expected)
})

test_that("riposte can reuse one table of sums for five combined tests", {
  # Interleave three blocks of five with 1, 2 and 3 treated. The block
  # means of rank and squared distance from the median rank are 3 and 2.
  # After riposte centers the columns both still contain whole numbers.
  block <- rep(1:3, 5)
  y <- c(4, 5, 2, 3, 1, 3, 2, 4, 1, 1, 3, 5, 5, 2, 4)
  z <- as.numeric(seq_along(y) %in% c(13, 2, 8, 3, 12, 15))
  reps <- list(ranks = rank, distance = function(x) { (rank(x) - 3)^2 })
  scores <- riposte::riposte_score_matrix(y, block, reps)$scores
  expect_equal(ncol(scores), 2)
  moments <- riposte::riposte_sw_moments(scores, z, block)
  mu <- moments$mu
  Sigma <- moments$Sigma
  B <- 1000L
  set.seed(981)
  draw <- fastRI::blocked_randomization_batches(z, block, B, sampler = "cpp")
  # riposte puts the observed assignment first. Random recurrences of
  # that assignment must remain in the sample too.
  Z <- cbind(z, draw(), deparse.level = 0)
  expected <- riposte:::riposte_perm_stats(scores, z, block, draws = Z)$stats
  set.seed(981)
  sums <- fastRI:::sample_rank_sums(scores, z, B, strata = block)
  expect_identical(colnames(sums), colnames(scores))
  joint <- rbind(crossprod(z, scores), sums)
  expect_identical(joint, expected)
  expect_equal(nrow(joint), B + 1L)

  # Compare each calculation from sums to riposte's own calculation
  # starting with the full assignment matrix, including its tie rules.
  reference <- list(
    quadratic = riposte:::riposte_quadratic(scores, z, block, draws = Z),
    cauchy = riposte:::riposte_cauchy(scores, z, block, draws = Z),
    hybrid = riposte:::riposte_hybrid(scores, z, block, draws = Z),
    maximum = riposte:::riposte_max(scores, z, block, draws = Z),
    minimum_p = riposte:::riposte_minp(scores, z, block, draws = Z),
    minimum_p_with_q = riposte:::riposte_minp(scores, z, block, draws = Z,
                                             quadratic = TRUE)
  )
  actual <- list(
    quadratic = riposte:::riposte_quadratic_from_T(joint, mu, Sigma),
    cauchy = riposte:::riposte_cauchy_from_T(joint),
    hybrid = riposte:::riposte_hybrid_from_T(joint, mu, Sigma),
    maximum = riposte:::riposte_max_from_T(joint, mu, sqrt(diag(Sigma))),
    minimum_p = riposte:::riposte_minp_from_T(joint, mu = mu, Sigma = Sigma),
    minimum_p_with_q = riposte:::riposte_minp_from_T(joint, mu = mu, Sigma = Sigma,
                                                    quadratic = TRUE)
  )
  for (method in names(reference)) {
    p <- reference[[method]]$p.value
    expect_true(is.finite(p) && p >= 1 / (B + 1) && p <= 1)
    expect_identical(actual[[method]], reference[[method]], info = method)
  }

  # In a separate check force a repeat of the observed assignment. For
  # each component count half the ties in its two-sided mid-p. Count
  # ties in full when comparing the minima across assignments.
  repeated <- rbind(joint, joint[1, , drop = FALSE])
  mid <- apply(repeated, 2, function(x) {
    (rank(-abs(x), ties.method = "average") - 0.5) / length(x)
  })
  smallest <- apply(mid, 1, min)
  fit <- riposte:::riposte_minp_from_T(repeated, mu = mu, Sigma = Sigma)
  expect_equal(fit$component_p, mid[1, ])
  expect_equal(fit$p.value, mean(smallest <= smallest[1]), tolerance = 0)

  # Include the quadratic statistic as in riposte's two-sided default.
  # Within each block the centered columns are permutations of
  # (-2,-1,0,1,2) and (2,-1,-2,-1,2). Their cross product is zero.
  # Their sums of squares are 10 and 14 with the same variance factor
  # across scores. Thus multiplying the quadratic by a positive constant
  # gives weights 70/10 and 70/14. Integer weights preserve exact ties.
  q <- 7 * repeated[, 1]^2 + 5 * repeated[, 2]^2
  q_mid <- (rank(-q, ties.method = "average") - 0.5) / length(q)
  smallest <- pmin(smallest, q_mid)
  fit <- riposte:::riposte_minp_from_T(repeated, mu = mu, Sigma = Sigma,
                                       quadratic = TRUE)
  expect_equal(fit$component_p, c(mid[1, ], quadratic = q_mid[1]))
  expect_equal(fit$p.value, mean(smallest <= smallest[1]), tolerance = 0)
})
