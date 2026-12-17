# Run against the isolated study build. one_draw comes unchanged from
# ../range/test-range.R. It reconstructs the random choices with R.
library(fastRI)
library(testthat)
source("reference.R")
source("study.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

# Do not round the fraction before applying either cutoff. These are
# literal intervals from the earlier comparison for 10,000 units.
method_for <- function(n, m, name) {
  p <- min(m, n - m) / n
  if (name == "current") {
    return(if (p >= 0.45) { "fair" } else { "direct" })
  }
  if (name == "rule") {
    if (p < 0.32) { return("direct") }
    if (p > 0.43) { return("fair") }
    return("eighths")
  }
  name
}

# Draw the pairs before the other strata, in factor level order.
# Interleaving the original observations must not change their identities.
reference <- function(z, block, method) {
  units <- split(seq_along(z), block)
  widths <- lengths(units)
  counts <- vapply(units, function(i) { sum(z[i]) }, numeric(1))
  pairs <- which(widths == 2 & counts == 1)
  result <- integer(length(z))
  if (length(pairs)) {
    words <- sample.int(2^30, ceiling(length(pairs) / 30), replace = TRUE) - 1L
    bits <- matrix(as.integer(intToBits(words)), 32)[1:30, , drop = FALSE]
    for (i in seq_along(pairs)) {
      result[units[[pairs[i]]]] <- c(1L - bits[i], bits[i])
    }
  }
  for (b in setdiff(seq_along(units), pairs)) {
    m <- counts[b]
    n <- widths[b]
    result[units[[b]]] <- if (m == 0 || m == n) {
      as.integer(m == n)
    } else {
      stopifnot(n > 56)
      one_draw(n, m, method_for(n, m, method))
    }
  }
  result
}

test_that("all attainable target counts and their complements are included", {
  expect_setequal(names(samplers), c("direct", "fair", "eighths", "current", "rule"))
  expect_identical(samplers[["current"]], "cpp_auto")
  expect_identical(samplers[["rule"]], "cpp_rule")
  cases <- designs()
  expect_equal(length(cases), 119)
  expect_equal(anyDuplicated(names(cases)), 0)
  for (n in c(60, 100, 500, 1000)) {
    same <- Filter(function(a) { all(table(a$block) == n) }, cases)
    treated <- vapply(same, function(a) {
      counts <- tapply(a$z, a$block, sum)
      number <- c("60" = 16, "100" = 10, "500" = 2, "1000" = 2)
      expect_equal(length(counts), number[[as.character(n)]])
      expect_equal(length(unique(counts)), 1)
      unname(counts[1])
    }, numeric(1))
    # At 60, 31%, 32% etc. cannot all be realized. Test every integer.
    low <- if (n == 60) { 18:27 } else { (30:45) * (n / 100) }
    expect_equal(sort(unname(treated)), sort(c(low, n - low)))
  }
  expect_equal(length(cases$previous$z), 10000)
  expect_equal(sum(cases$previous$z), 5280)
  expect_equal(as.numeric(table(cases$previous$block)), rep(c(2,57,61,100,80,100,100),20))
  expect_equal(as.numeric(tapply(cases$previous$z, cases$previous$block, sum)),
               rep(c(1, 26, 33, 45, 64, 55, 40), 20))
  for (name in c("interior", "boundary")) {
    case <- cases[[name]]
    expect_equal(as.numeric(table(case$block)), c(2,60,60,100,100,500,500,1000,1000))
    expect_true(any(diff(as.integer(case$block)) < 0))
    target <- if (name == "interior") {
      c(1,24,36,37,63,190,310,400,600)
    } else {
      c(1,19,34,32,57,159,284,319,569)
    }
    expect_equal(as.numeric(tapply(case$z, case$block, sum)), target)
  }
})

test_that("every stratum uses the intended method and draws independent labels", {
  for (a in designs()) {
    # In the mixed designs all assignments must retain each actual
    # stratum count, even if the overall fraction suggests a fair start.
    counts <- as.numeric(tapply(a$z, a$block, sum))
    for (name in names(samplers)) {
      B <- if (length(unique(table(a$block))) == 1) { 3L } else { 9L }
      set.seed(901)
      expected <- replicate(B, { reference(a$z, a$block, name) })
      after <- .GlobalEnv$.Random.seed
      set.seed(901)
      draw <- blocked_randomization_batches(a$z, a$block, B, B, "integer", samplers[[name]])
      actual <- cbind(draw(1), draw())
      expect_true(identical(actual, expected), info = paste(name, length(a$z), sum(a$z)))
      expect_true(all(rowsum(actual, a$block) == counts))
      expect_identical(.GlobalEnv$.Random.seed, after)
      expect_null(draw())
      scores <- cbind(rank = seq_along(a$z), signed = a$y, square = a$y^2)
      set.seed(901)
      totals <- sample_rank_sums(scores, a$z, B, a$block, samplers[[name]])
      expect_identical(totals, crossprod(expected, scores))
      expect_identical(.GlobalEnv$.Random.seed, after)
    }
  }
})

test_that("the rule preserves small strata and does not round nearby fractions", {
  # Reference choices are stated as counts to check the fraction rule
  # independently of both C++ and method_for above.
  for (n in c(56L, 57L, 60L, 100L, 500L, 1000L)) {
    low <- switch(as.character(n), "56" = 22, "57" = 18:19, "60" = c(19,20,25,26),
                  "100" = c(31,32,43,44), "500" = c(159,160,215,216),
                  "1000" = c(319,320,430,431))
    choices <- if (n == 56L) {
      "current"
    } else if (n == 57L) {
      c("direct", "eighths")
    } else {
      c("direct", "eighths", "eighths", "fair")
    }
    for (j in seq_along(low)) {
      for (m in c(low[j], n - low[j])) {
        z <- as.integer(seq_len(n) <= m)
        set.seed(915)
        expected <- sample_rank_sums(seq_len(n), z, 41, sampler = samplers[[choices[j]]])
        after <- .GlobalEnv$.Random.seed
        set.seed(915)
        expect_identical(sample_rank_sums(seq_len(n), z, 41, sampler = "cpp_rule"), expected)
        expect_identical(.GlobalEnv$.Random.seed, after)
      }
    }
  }
})

test_that("the timed upper tails condition on strata and retain all ties", {
  # A constant added within a stratum shifts the observed sum and
  # every simulated sum by that constant times the fixed count.
  # Pooling any strata could preserve the grand count yet fail here.
  a <- designs()$interior
  z <- a$z
  block <- a$block
  y <- rep(c(1,-1,0,0,0), length.out = length(z))
  shift <- as.numeric(block)
  for (method in c(names(samplers), "libcoin")) {
    set.seed(929)
    x <- trial(method, y, z, block, 501L)
    after <- .GlobalEnv$.Random.seed
    set.seed(929)
    shifted <- trial(method, y + shift, z, block, 501L)
    expect_identical(.GlobalEnv$.Random.seed, after)
    expect_equal(shifted$observed, sum((y + shift) * z))
    expect_equal(shifted$sums, x$sums + sum(shift * z), tolerance = 0)
    expect_equal(shifted$p, x$p, tolerance = 1e-14)
    set.seed(929)
    if (method == "libcoin") {
      fit <- libcoin::LinStatExpCov(matrix(as.numeric(z)), matrix(as.numeric(y)),
                                    block = block, nresample = 501L)
      expected <- as.numeric(fit$PermutedLinearStatistic)
      expect_identical(expected, x$sums)
      expect_identical(.GlobalEnv$.Random.seed, after)
    } else {
      draw <- blocked_randomization_batches(z, block, 501, 501, sampler = samplers[[method]])
      expected <- drop(crossprod(draw(), y))
      expect_identical(expected, x$sums)
      expect_identical(.GlobalEnv$.Random.seed, after)
    }
    obs <- sum(y[z == 1])
    ties <- sum(expected == obs)
    strict <- sum(expected > obs)
    expect_equal(x$observed, obs)
    expect_true(ties > 0 && strict > 0 && strict + ties < 501)
    expect_equal(x$ties, ties)
    expect_equal(x$p, (1 + ties + strict) / 502, tolerance = 1e-14)
  }
})
