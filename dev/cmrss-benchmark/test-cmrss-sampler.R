# Can we speed up the test and limits while keeping CMRSS's seeded draws?
# "native" calls the installed package. "cmrss" keeps its sampler in
# the private copies that use all five changes to the analysis.
library(testthat)
source("dev/cmrss-benchmark/public.R")
source("dev/cmrss-benchmark/whole-tail.R")
source("dev/cmrss-benchmark/joint-observed.R")
source("dev/cmrss-benchmark/treated-order.R")

# The installed package alone would also give the right answers. Require
# the optimized calculations for every hypothesis in both examples.
check_optimized <- function(run, data, B, quantile) {
  test_arms <- list()
  arms <- list()
  used <- c(FALSE, FALSE)
  sums <- tails <- 0L
  finish <- function() {
    stopifnot(sums == 1L, tails == 4L)
  }
  begin <- function(Z, saved) {
    if (length(test_arms) > 0L) {
      finish()
    }
    sums <<- tails <<- 0L
    if (!length(arms)) {
      stopifnot(is.null(saved))
      test_arms <<- c(test_arms, list(Z))
    } else {
      arm <- length(arms)
      stopifnot(!is.null(saved), identical(Z, arms[[arm]]))
      used[arm] <<- TRUE
    }
  }
  watched <- ordered_min_p
  body(watched) <- substitute({
    observe(Z, ind.sort.treat)
    original
  }, list(observe = begin, original = body(watched)))
  observed <- function(ranks, scores) {
    sums <<- sums + 1L
    joint_observed(ranks, scores)
  }
  share <- function(stat.null, stat.min) {
    stopifnot(sums == 1L)
    tails <<- tails + 1L
    cpp_share(stat.null, stat.min)
  }
  # In a balanced experiment both labelings have the same size.
  # Compare the treatment vectors for the tests and the limits.
  record_arm <- function(Z) {
    arms <<- c(arms, list(Z))
  }
  limits <- ordered_limits
  body(limits) <- substitute({
    record(Z)
    original
  }, list(record = record_arm, original = body(limits)))
  got <- run(data, B, "cmrss", quantile = quantile, limits = limits,
             min_p = watched, share = share, observed = observed)
  finish()
  sizes <- c(sum(data$z), sum(1 - data$z))
  expect_equal(got$counts, rep(sizes, 2))
  expect_identical(test_arms, list(data$z, 1 - data$z))
  expect_identical(arms, list(data$z, 1 - data$z))
  expect_identical(used, c(TRUE, TRUE))
  got
}

test_that("the five changes retain every draw and both one-sided p-values", {
  y <- 1:64
  z <- as.numeric(y %in% c(seq(2, 59, 3), 61:64))
  data <- data.frame(y, z)
  # Cross CMRSS's 1000-draw batch boundary. Unequal arm sizes distinguish
  # the original and reversed labelings for the test and for the limits.
  B <- 1001L
  sizes <- c(24L, 40L, 24L, 40L)
  set.seed(902)
  ref <- CMRSS::cmrss(y ~ z, data = data, quantile = 1, c = 0, set = "all",
                      scores = "stephenson", s = c(2, 6, 10, 30),
                      nperm = B, alpha = 0.05, tol = 0.01)
  after <- .Random.seed
  expect_gt(ref$test$p.value, 0)
  expect_lt(ref$test$p.value, 1)
  expect_true(any(is.finite(ref$bounds$lower)))

  # Reconstruct the index vectors in the order CMRSS 0.2.25 draws them.
  # The same final RNG state alone would miss a change in draw order.
  set.seed(902)
  expected <- lapply(sizes, function(m) {
    replicate(B, sample.int(64L, m, replace = FALSE))
  })
  expect_identical(.Random.seed, after)
  methods <- lapply(c(2, 6, 10, 30), function(s) {
    list(name = "Stephenson", s = s, scale = FALSE)
  })
  side <- function(treatment, outcome, indices) {
    draws <- apply(indices, 2, function(i) { as.numeric(1:64 %in% i) })
    CMRSS::comb_p_val_cre(treatment, outcome, 64, 0, methods,
                          nperm = B, Z.perm = draws)
  }
  # Doubling the smaller p-value can hide a change in the other one.
  sides <- c(side(z, y, expected[[1]]), side(1 - z, -y, expected[[2]]))
  expect_identical(ref$test$p.value, min(1, 2 * min(sides)))

  # Observe sample.int() in a private copy of CMRSS's sampler. Neither
  # fastRI generator should run, even for the second set of limits.
  scope <- new.env(parent = globalenv())
  sys.source("dev/cmrss-benchmark/public.R", envir = scope)
  expect_identical(scope$draw_cmrss, CMRSS:::null_stats_cre)
  scope$draw_sums <- scope$draw_matrix <- function(...) {
    stop("Unexpected fastRI draw")
  }
  sampler <- scope$draw_cmrss
  probe <- new.env(parent = environment(sampler))
  environment(sampler) <- probe
  index <- 0L
  probe$sample.int <- function(...) {
    draw <- base::sample.int(...)
    index <<- index + 1L
    call <- (index - 1L) %/% B + 1L
    column <- (index - 1L) %% B + 1L
    stopifnot(identical(draw, expected[[call]][, column]))
    draw
  }
  scope$draw_cmrss <- sampler

  set.seed(902)
  got <- check_optimized(scope$public_analysis, data, B, 1)
  expect_identical(.Random.seed, after)
  expect_equal(index, 4 * B)
  expect_identical(got$side_p, sides)
  expect_identical(got$fit$test, ref$test)
  expect_identical(got$fit$bounds, ref$bounds)
})

test_that("seed 602 retains the finite limit that changed with fastRI draws", {
  # Reproduce the 500-unit example from public-worker.R and the actual
  # discrepancy in docs/cmrss-three-way.md. Both samplers gave p = 0.
  # With fastRI the lower limit for effect 37 was unbounded below.
  set.seed(314)
  z <- as.numeric(1:500 %in% sample.int(500L, 250L))
  data <- data.frame(z = z, y = rnorm(500L) + z)
  set.seed(602)
  got <- check_optimized(public_analysis, data, 10000L, 0.95)
  expect_identical(got$fit$bounds$k, 1:500)
  expect_equal(got$fit$bounds$lower[c(37, 475)], c(-3.92, 0.57))
  expect_equal(sum(is.finite(got$fit$bounds$lower)), 464)
  expect_equal(got$fit$test$p.value, 0)
})
