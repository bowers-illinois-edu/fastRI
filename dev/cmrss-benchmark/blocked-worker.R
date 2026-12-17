# One complete test and the 64 simultaneous lower limits per R process.
source("dev/cmrss-benchmark/blocked.R")
args <- commandArgs(TRUE)
design <- args[1]
scores <- args[2]
sampler <- args[3]
seed <- as.integer(args[4])
output <- args[5]
stopifnot(packageVersion("CMRSS") == "0.2.26", packageVersion("fastRI") == "0.0.0.9005",
          packageVersion("RIQITE") == "1.0.2", requireNamespace("highs"))

# Hold the sample size and overall treated fraction fixed. With 16 of
# 32 treated in the last design, CMRSS samples subsets instead of
# caching every possible choice of treated units.
sizes <- switch(design, pairs = rep(2, 32), mixed = c(rep(2, 16), 4, 4, 8, 16),
                larger = c(16, 16, 32))
treated <- switch(design, pairs = rep(1, 32), mixed = c(rep(1, 16), 1, 3, 2, 10),
                  larger = c(4, 12, 16))
block <- factor(rep(seq_along(sizes), sizes))
n <- length(block)
set.seed(314)
z <- unlist(Map(function(m, size) {
  as.integer(seq_len(size) %in% sample.int(size, m))
}, treated, sizes))
y <- rnorm(n) + 0.75 * z
stopifnot(n == 64L, sum(z) == 32L, all(tapply(z, block, sum) == treated))
combination <- if (scores == "polynomial2") { 2L } else { 1L }
build <- if (scores == "stephenson1") {
  CMRSS:::stephenson_methods
} else {
  CMRSS:::polynomial_methods
}

# Break out the time for drawing and scoring without drawing again.
# Compile the same functions for both samplers before starting the timer.
compute_null <- compiler::cmpfun(blocked_null)
blocked_analysis <- compiler::cmpfun(blocked_analysis)
score_batch <- compiler::cmpfun(score_batch)
times <- numeric()
blocked_null <- function(...) {
  start <- proc.time()[["elapsed"]]
  result <- compute_null(...)
  times <<- c(times, proc.time()[["elapsed"]] - start)
  result
}

# CMRSS uses up to 5 million assignment entries per batch. Use that
# same size for both samplers so the only change is how we draw.
B <- 10000L
batch_size <- min(B, floor(5e6 / n))
# Unmodified CMRSS can reuse scores inside its public functions.
# Use these calls as a separate baseline for the whole analysis.
native_test <- function(Z, Y, methods) {
  CMRSS::pval_comb_block(
    Z, Y, k = 60L - sum(1 - Z), c = 0, block = block,
    methods.list.all = methods, opt.method = "ILP_highs",
    comb.method = combination, null.max = B, statistic = FALSE
  )
}

set.seed(seed)
elapsed <- system.time({
  methods <- build(c(2, 3), sizes)
  if (sampler == "native") {
    p1 <- native_test(z, y, methods)
    p2 <- native_test(1 - z, -y, methods)
    lower <- CMRSS::com_block_conf_quant_larger(
      z, y, block, set = "all", methods.list.all = methods,
      opt.method = "ILP_highs", comb.method = combination,
      null.max = B, alpha = 0.1, tol = 0.01
    )
    fit <- list(p.value = min(1, 2 * min(p1, p2)), lower = lower)
  } else {
    fit <- blocked_analysis(z, y, block, methods, combination, k = 60L, c = 0,
                            alpha = 0.1, tol = 0.01, nperm = B,
                            batch_size = batch_size, sampler = sampler)
  }
})
stopifnot(length(fit$lower) == n, !anyNA(fit$lower),
          is.finite(fit$p.value), any(is.finite(fit$lower)))
if (sampler == "native") {
  # No instrumentation inside unmodified CMRSS.
  times <- NA_real_
} else {
  stopifnot(length(times) == 4L)
  for (side in list(fit$treat, fit$control)) {
    stopifnot(length(side$test.null) == B, length(side$limit.null) == B,
              all(is.finite(side$test.null)), all(is.finite(side$limit.null)),
              all(is.finite(side$test)), length(side$lower) == n / 2)
  }
}
row <- data.frame(design, scores, sampler, seed, n, B, batch_size,
                  elapsed = elapsed[["elapsed"]], null_seconds = sum(times),
                  cpu = sum(elapsed[1:2]), p = fit$p.value,
                  finite = sum(is.finite(fit$lower)),
                  lower60 = fit$lower[60], lower64 = fit$lower[64])
write.csv(row, output, row.names = FALSE)
