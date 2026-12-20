# Run only against an installed candidate in an isolated R session.
# Verify that the public calls reach the registered C++ routine
# and reuse its three results only within one fit at the same tilt.
library(fastRI)
library(testthat)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
location <- normalizePath(file.path(args[1], "fastRI"), mustWork = TRUE)
stopifnot(identical(normalizePath(find.package("fastRI")), location))

# Even a registered but unused routine would pass a registration check.
# Disabling the symbol must interrupt the public test at the native call.
test_that("a new interior sum cannot silently use the R recursion", {
  local_mocked_bindings(C_joint_tilt = NULL, .package = "fastRI")
  one <- fastperm_spa_linear(c(-1, 0, 1), c(0, 1, 0), rep(1, 3), "greater")
  expect_equal(one$p.value, 2/3)
  err <- tryCatch(
    fastperm_spa_linear(rep(c(-1, 1), 4), c(rep(0:1, 3), 1:0),
                        rep(1:4, each = 2), "greater"),
    error = identity
  )
  expect_s3_class(err, "error")
  expect_identical(conditionCall(err)[[1]], as.name(".Call"))
})

test_that("interior sums use the compiled calculation and exact cases bypass it", {
  ns <- asNamespace("fastRI")
  native <- getDLLRegisteredRoutines(getLoadedDLLs()[["fastRI"]])$.Call
  expect_true("C_joint_tilt" %in% names(native))
  expect_equal(native[["C_joint_tilt"]]$numParameters, 4)
  # Record each entry to the native wrapper in this process only.
  seen <- numeric()
  trace(".joint_tilt", where = ns, print = FALSE,
        tracer = function() { seen <<- c(seen, 1) })
  on.exit(untrace(".joint_tilt", where = ns), add = TRUE)
  one <- fastperm_spa_linear(c(-1, 0, 1), c(0, 1, 0), rep(1, 3), "greater")
  expect_equal(one$p.value, 2/3)
  expect_length(seen, 0L)
  x <- rep(c(-1, 1), 4)
  b <- rep(1:4, each = 2)
  z <- c(rep(0:1, 3), 1:0)
  fit <- fastperm_spa_linear(x, z, b, "two.sided")
  expect_gt(length(seen), 0L)
  expect_true(fit$p.value > 0 && fit$p.value < 1)

  first <- fastperm_linear_cgf(x, z, b)$scaled
  second <- fastperm_linear_cgf(x[1:2], z[1:2], b[1:2])$scaled
  seen <- numeric()
  h <- 0.375
  expect_equal(first$d1(h), 4 * tanh(h), tolerance = 1e-12)
  expect_equal(first$cgf(h), 4 * log(cosh(h)), tolerance = 1e-12)
  expect_equal(first$d2(h), 4 * (1 - tanh(h)^2), tolerance = 1e-12)
  expect_length(seen, 1L)
  expect_equal(second$d1(h), tanh(h), tolerance = 1e-12)
  expect_equal(first$d1(h), 4 * tanh(h), tolerance = 1e-12)
  expect_length(seen, 2L)
  invisible(first$d2(h + .Machine$double.eps))
  expect_length(seen, 3L)

  # R rounds tanh(20) to 1. Computing the variance as 1 - tanh(20)^2
  # would lose the entire contribution of the lower score.
  odds <- exp(-40)
  variance <- 4 * odds / (1 + odds)^2
  expect_lt(abs(second$d2(20) / variance - 1), 1e-12)
})
