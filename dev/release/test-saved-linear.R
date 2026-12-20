# Run "save" and "read" in separate Rscript --vanilla processes.
# Repeat the read with the candidate library for both the old and new fits.
# A pointer to a compiled function in the first process cannot be reused
# in the second. A new threshold forces a calculation after reopening.
library(fastRI)
library(testthat)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L, args[1] %in% c("save", "read"))
path <- args[2]
location <- normalizePath(file.path(args[3], "fastRI"), mustWork = TRUE)
stopifnot(identical(normalizePath(find.package("fastRI")), location))
print(c(location, as.character(packageVersion("fastRI"))))

# In eight pairs with scores -1 and 1 the log moment generating
# function is 8*log(cosh(h)). Its derivative is 8*tanh(h).
upper <- function(t) {
  h <- atanh(t / 8)
  w <- sqrt(2 * (h * t - 8 * log(cosh(h))))
  u <- h * sqrt(8 * (1 - (t / 8)^2))
  stats::pnorm(w, lower.tail = FALSE) + stats::dnorm(w) * (1/u - 1/w)
}

set.seed(902)
before <- .Random.seed
if (args[1] == "save") {
  stopifnot(!file.exists(path))
  x <- rep(c(-1, 1), 8)
  z <- c(rep(0:1, 6), rep(1:0, 2))
  b <- rep(1:8, each = 2)
  fit <- fastperm_spa_linear(x, z, b, "greater")
  expect_equal(fit$p.value, upper(4), tolerance = 1e-9)
  # Include a second object whose tail has never been evaluated.
  fresh <- fastperm_linear_cgf(2 * x, z, b)
  saveRDS(list(fit = fit, fresh = fresh), path)
} else {
  saved <- readRDS(path)
  expect_equal(saved$fit$p.value, upper(4), tolerance = 1e-9)
  for (unit in c(1, 2)) {
    cg <- if (unit == 1) { saved$fit$cgf } else { saved$fresh }
    for (t in c(2, 6, 4, 2)) {
      expect_equal(saddlepoint_tail(cg, unit * t), upper(t), tolerance = 1e-9)
      lower <- saddlepoint_tail(cg, -unit * t, lower.tail = TRUE, log.p = TRUE)
      expect_equal(lower, log(upper(t)), tolerance = 1e-9)
    }
    expect_equal(saddlepoint_tail(cg, 8 * unit), 1/256)
  }
}
expect_identical(.Random.seed, before)
