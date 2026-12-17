# The reference uses exact fractions and a matrix of assignments. The
# prototype should draw each assignment once for all six representations.
library(testthat)
library(fastRI)
source(Sys.getenv("RIPOSTE_EXACT_HELPER"))
source("dev/riposte-sums/joint.R")

check_joint <- function(y, yq, z, block, B, batch, seed, decimals = NULL,
                        alternative = "two.sided", rule = "midp") {
  scores <- exact_scores_all(yq, block)
  set.seed(seed)
  sampler <- blocked_randomization_batches(z, block, B, batch_size = 23L, sampler = "cpp")
  batches <- lapply(seq_len(ceiling(B / 23)), function(j) { sampler() })
  G <- do.call(cbind, c(list(z), batches))
  stopifnot(ncol(G) == B + 1L, is.null(sampler()))
  after <- .GlobalEnv$.Random.seed
  signed <- lapply(scores, exact_sums, G = G)
  expected <- vapply(signed, exact_pvalues, numeric(ncol(G)),
                     alternative = alternative, rule = rule)
  kept <- character()
  if (alternative == "two.sided") {
    q <- exact_quadratic(scores, block, G)
    kept <- q$kept
    expected <- cbind(expected, quadratic = exact_pvalues(q$q, "greater", rule))
  }
  # Compare every minimum to all minima. In particular, tied minima
  # count in full even when we gave ties half weight within a component.
  minima <- apply(expected, 1, min)
  combined <- vapply(minima, function(m) { mean(minima <= m) }, numeric(1))
  set.seed(seed)
  result <- joint_minp(y, z, block, B, batch_size = batch, decimals = decimals,
                       alternative = alternative, rule = rule)
  expect_identical(.GlobalEnv$.Random.seed, after)
  # Replaying one seed twice can give the same RNG state. Count calls
  # to finish() in the C++ sampler for each batch, excluding observation.
  starts <- seq.int(1L, B, by = batch)
  expect_equal(result$draws_per_call, pmin(batch, B - starts + 1L))
  expect_identical(names(result$sums), names(scores))
  for (name in names(scores)) {
    # Opposite signed totals can have equal two-sided p-values.
    s <- result$sums[[name]]
    expect_length(s$num, B + 1L)
    expect_length(s$den, 1L)
    expect_true(s$den > 0)
    expect_true(all(gmp::as.bigq(s$num, s$den) == signed[[name]]), info = name)
  }
  expect_identical(result$kept, kept)
  if (alternative == "two.sided") {
    expect_length(result$quadratic$num, B + 1L)
    expect_length(result$quadratic$den, 1L)
    expect_true(result$quadratic$den > 0)
    expect_true(all(gmp::as.bigq(result$quadratic$num, result$quadratic$den) == q$q))
  } else {
    expect_null(result$quadratic)
  }
  expect_identical(result$components, expected)
  expect_identical(result$combined, combined)
  expect_identical(result$p.value, combined[1])
  list(G = G, result = result)
}

test_that("all six sums and the quadratic refer to the same assignment", {
  # Interleaved blocks of unequal sizes. One is fixed. In block a the
  # median absolute deviation is zero, so Huber uses the fallback scale.
  block <- factor(c("b", "a", "c", "b", "a", "b", "a", "c", "a", "b", "a"),
                  levels = c("c", "a", "b"))
  z <- c(1, 0, 1, 0, 1, 0, 1, 1, 0, 0, 1)
  y <- c(-9, 0, 1, -2, 0, 1, 0, 2, 2, 7, 33) / 10
  for (batch in c(1L, 17L, 251L)) {
    run <- check_joint(y, exact_decimals(y, 1), z, block, 251L, batch, 702, 1L)
    # The observed assignment comes first. Keep every random recurrence.
    repeated <- colSums(run$G == z) == length(z)
    expect_gt(sum(repeated), 1L)
    expect_true(all(run$result$combined[repeated] == run$result$p.value))
  }
})

test_that("the quadratic changes the two-sided minimum-p test in four pairs", {
  # Treat the higher outcome in pairs 1 and 2 and the lower in 3 and 4.
  # Only raw and rank enter the quadratic. Huber duplicates rank up to
  # scale. The three distance scores are constant within each pair.
  block <- factor(rep(1:4, each = 2))
  y <- c(0, 1, 0, 2, 0, 3, 0, 4)
  z <- c(0, 1, 0, 1, 1, 0, 1, 0)
  run <- check_joint(y, gmp::as.bigq(y), z, block, 256L, 19L, 412)
  expect_identical(run$result$kept, c("raw", "rank"))
  # Recalculate the p-values with each assignment included exactly once.
  # Four bits indicate which pairs had the high outcome treated.
  code <- drop(crossprod(2^(0:3), run$G[c(2, 4, 6, 8), ]))
  pick <- which(!duplicated(code))
  expect_length(pick, 16L)
  scores <- exact_scores_all(gmp::as.bigq(y), block)
  sums <- lapply(run$result$sums, function(s) {
    list(num = s$num[pick], den = s$den)
  })
  full <- joint_combine(sums, scores, z, block)
  # The observed quadratic is 16/5. Only treating all four high or
  # all four low gives a larger value. The complement ties the observed
  # value. Hence its mid-p is (2 + 2/2)/16. Two more assignments reach
  # this minimum through the raw sum alone (absolute raw sum 4).
  expect_true(gmp::as.bigq(full$quadratic$num[1], full$quadratic$den) ==
                gmp::as.bigq(16, 5))
  expect_equal(unname(full$components[1, "quadratic"]), 3/16, tolerance = 0)
  six <- apply(full$components[, 1:6], 1, min)
  expect_equal(mean(six <= six[1]), 1, tolerance = 0)
  expect_equal(full$p.value, 6/16, tolerance = 0)
  expect_identical(full$combined, full$combined[match(15 - code[pick], code[pick])])
})

test_that("rounding two quadratic statistics to one would create a tie", {
  # Move the high treatment from pair 2 to pair 3. Both quadratic
  # values round to one in R. Pair 3 gives the larger exact value.
  y <- c(0, 1e10, 0, 2e10, 0, 2e10 + 1, 0, 3e10)
  z <- c(1, 0, 0, 1, 1, 0, 1, 0)
  block <- factor(rep(1:4, each = 2))
  run <- check_joint(y, gmp::as.bigq(y), z, block, 256L, 19L, 412)
  code <- drop(crossprod(2^(0:3), run$G[c(2, 4, 6, 8), ]))
  pick <- match(0:15, code)
  expect_false(anyNA(pick))
  q <- run$result$quadratic$num[pick]
  expect_true(q[3] < q[5])
  # Codes 2 and 4 occur in positions 3 and 5. Each ties its complement.
  # Twelve values exceed the first, ten exceed the second.
  p <- exact_pvalues(q, "greater", "midp")
  expect_equal(p[c(3, 5)], c(13, 11) / 16, tolerance = 0)
})

test_that("the quadratic keeps only sums with enough unexplained variance", {
  # If the four pair gaps are a +/- 1 in equal numbers, regressing
  # rank sums on raw sums leaves fraction 1/(a^2 + 1) unexplained.
  # The cutoff in riposte's December 14 draft is 1/2^26.
  block <- factor(rep(1:4, each = 2))
  z <- rep(1:0, 4)
  for (a in c(8191, 8192)) {
    y <- as.vector(rbind(rep(0, 4), a + c(-1, -1, 1, 1)))
    run <- check_joint(y, gmp::as.bigq(y), z, block, 31L, 7L, 42)
    kept <- if (a == 8191) { c("raw", "rank") } else { "raw" }
    expect_identical(run$result$kept, kept)
  }
})

test_that("a one-sided test excludes the quadratic and respects the tie rule", {
  y <- c(3, 4, 5, 40, 3, 7, 18, 9, 12, 22)
  block <- factor(rep(1:2, c(4, 6)))
  z <- as.numeric(1:10 %in% c(1, 8, 9))
  for (alt in c("greater", "less")) {
    for (rule in c("midp", "randomization")) {
      check_joint(y, gmp::as.bigq(y), z, block, 127L, 32L, 51,
                  alternative = alt, rule = rule)
    }
  }
})

test_that("unequal score widths survive both large-block sampling algorithms", {
  # Complete randomization, then balanced and unbalanced large blocks
  # separated by a four-unit block. Include the final short batch.
  set.seed(811)
  y <- rnorm(124)
  check_joint(y, exact_read15(y), rep(1:0, 62), factor(rep(1, 124)),
              33L, 8L, 812)
  y[61:64] <- 1:4
  block <- factor(rep(1:3, c(60, 4, 60)))
  z <- c(rep(1:0, 30), 1, 0, 0, 0, rep(1:0, c(40, 20)))
  check_joint(y, exact_read15(y), z, block, 33L, 8L, 813,
              rule = "randomization")
})
