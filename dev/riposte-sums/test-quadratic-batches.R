# Run on Koelsch against the frozen riposte functions and the existing
# C++ adapter. Change only how many assignments we send for evaluation.
library(testthat)
library(fastRI)
source(Sys.getenv("RIPOSTE_EXACT_HELPER"))
source("dev/riposte-sums/joint.R")

test_that("a tie across batches contributes to the whole randomization distribution", {
  # Q = N*(x-y)^2 + x^2. The observed value 1 recurs at the very end
  # with both signs reversed. N and N+1 must stay distinct even if
  # we process them on opposite sides of a batch boundary.
  N <- gmp::as.bigz(2)^4600
  x <- gmp::as.bigz(c(1, 0, 1, 0, -1))
  y <- gmp::as.bigz(c(1, 1, 0, 0, -1))
  weights <- c(N + 1, -2 * N, N)
  expected <- c(gmp::as.bigz(1), N, N + 1, gmp::as.bigz(c(0, 1)))
  for (size in c(1L, 2L, 5L, 8L)) {
    q <- cpp_quadratic_batches(list(x, y), weights, size)
    expect_s3_class(q, "bigz")
    expect_length(q, 5L)
    expect_true(all(q == expected))
    # Two larger values and two ties among five assignments.
    expect_equal(draft$riposte_exact_p(q, "midp")[1], 3/5, tolerance = 0)
    expect_equal(draft$riposte_exact_p(q, "randomization")[1], 4/5, tolerance = 0)
  }
})

monitor_transfers <- function() {
  # Count the rows sent for conversion before each call into C++.
  # Checking only the results would let an implementation ignore the limit.
  run <- new.env(parent = globalenv())
  sys.source("dev/riposte-sums/joint.R", envir = run)
  original <- run$cpp_quadratic
  run$cpp_quadratic <- function(nums, weights) {
    sizes <- lengths(nums, use.names = FALSE)
    stopifnot(all(sizes == sizes[1]), all(vapply(nums, gmp::is.bigz, logical(1))))
    run$sent <- c(run$sent, sizes[1])
    original(nums, weights)
  }
  run
}

test_that("only the transfer of exact sums changes with the requested batch size", {
  run <- monitor_transfers()
  # With 4096 draws the observed assignment makes a final row necessary
  # for each proposed limit. The sampler still draws 128 at a time.
  for (limit in list(NULL, 128L, 512L, 2048L)) {
    run$sent <- integer()
    set.seed(902)
    out <- run$joint_minp(1:4, c(0, 1, 0, 0), factor(rep(1, 4)), 4096L,
                          batch_size = 128L, cpp_cov = TRUE, cpp_eval = TRUE,
                          eval_batch = limit)
    expected <- if (is.null(limit)) { 4097L } else { c(rep(limit, 4096L / limit), 1L) }
    expect_identical(run$sent, expected)
    expect_equal(out$draws_per_call, rep(128L, 32L))
    expect_identical(out$kept, c("raw", "mean_dist"))
    if (is.null(limit)) {
      ref <- out
    } else {
      expect_length(out$quadratic$num, 4097L)
      expect_true(all(out$quadratic$num == ref$quadratic$num))
      expect_identical(out$quadratic$den, ref$quadratic$den)
      expect_identical(out$components, ref$components)
      expect_identical(out$combined, ref$combined)
    }
  }
})

check_batches <- function(y, z, block, kept, rule) {
  # Use the original R calculation independently of the C++ batching
  # code. Include every occurrence of a repeated assignment.
  set.seed(901)
  ref <- joint_minp(y, z, block, 257L, rule = rule, cpp_cov = FALSE, cpp_eval = FALSE)
  after <- .GlobalEnv$.Random.seed
  expect_identical(ref$kept, kept)
  run <- monitor_transfers()
  transfers <- list(rep(1L, 258L), rep(43L, 6L), c(128L, 128L, 2L), 258L)
  for (i in seq_along(transfers)) {
    limit <- c(1L, 43L, 128L, 512L)[i]
    run$sent <- integer()
    set.seed(901)
    out <- run$joint_minp(y, z, block, 257L, rule = rule, cpp_cov = TRUE,
                          cpp_eval = TRUE, eval_batch = limit)
    expect_identical(run$sent, transfers[[i]])
    expect_identical(.GlobalEnv$.Random.seed, after)
    expect_identical(out$draws_per_call, ref$draws_per_call)
    expect_identical(out$sums, ref$sums)
    expect_identical(out$kept, kept)
    expect_length(out$quadratic$num, 258L)
    expect_true(all(out$quadratic$num == ref$quadratic$num))
    expect_identical(out$quadratic$den, ref$quadratic$den)
    expect_identical(out$components, ref$components)
    expect_identical(out$combined, ref$combined)
    expect_identical(out$p.value, ref$p.value)
  }
}

test_that("all seven component p-values and the combined test use every assignment", {
  set.seed(101)
  y <- rnorm(36)
  six <- c("raw", "rank", "mean_dist", "mean_rank_dist", "max_dist", "huber")
  for (rule in c("midp", "randomization")) {
    check_batches(y, rep(1:0, 18), factor(rep(1:3, 12)), six, rule)
    # Only 16 assignments are possible. Each ties its complement in
    # the quadratic. Only the raw sum survives the variance cutoff.
    gaps <- 8192 + c(-1, -1, 1, 1)
    check_batches(as.vector(rbind(0, gaps)), rep(1:0, 4),
                  factor(rep(1:4, each = 2)), "raw", rule)
  }
})

test_that("splitting the 16 assignments preserves the quadratic contribution", {
  # As in test-joint.R, treat the higher outcome in pairs one and two.
  # Enumerate each assignment once. The complement is in the last batch.
  y <- c(0, 1, 0, 2, 0, 3, 0, 4)
  block <- factor(rep(1:4, each = 2))
  high <- t(as.matrix(expand.grid(rep(list(0:1), 4))))
  high <- high[, c(4, setdiff(1:16, c(4, 13)), 13)]
  G <- rbind(1 - high, high)[c(1, 5, 2, 6, 3, 7, 4, 8), ]
  scores <- exact_scores_all(gmp::as.bigq(y), block)
  sums <- lapply(scores, function(score) {
    total <- exact_sums(score, G)
    den <- common_denominator(gmp::denominator(total))
    list(num = integer_scores(total, den), den = den)
  })
  run <- monitor_transfers()
  run$sent <- integer()
  out <- run$joint_combine(sums, scores, G[, 1], block, cpp_cov = TRUE,
                           cpp_eval = TRUE, eval_batch = 5L)
  expect_identical(run$sent, c(5L, 5L, 5L, 1L))
  # Two assignments exceed the observed quadratic and two tie it.
  # Two more reach the same minimum through the raw sum alone.
  expect_equal(unname(out$components[c(1, 16), "quadratic"]), rep(3/16, 2), tolerance = 0)
  six <- apply(out$components[, 1:6], 1, min)
  expect_equal(mean(six <= six[1]), 1, tolerance = 0)
  expect_equal(out$p.value, 6/16, tolerance = 0)
})
