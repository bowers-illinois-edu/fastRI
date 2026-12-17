# Hold data preparation and package loading fixed across methods. Timing
# includes each new fit through the p-value, including any garbage collection
# inside a series of calls. Peak memory is measured in separate R sessions.
suppressPackageStartupMessages(library(coin))
library(fastRI)
options(warn = 2)
source("cases.R")
exact_tail <- getFromNamespace(".exact_linear_tail", "fastRI")
args <- commandArgs(TRUE)
design <- args[1]
mode <- args[2]
out <- args[3]
target <- as.numeric(args[4])
x <- cases[[design]]
stopifnot(!is.null(x), target > 0, target <= 1)
paired <- design %in% c("pairs", "varying_pairs")
d <- data.frame(score = x$score, arm = factor(x$z, levels = 1:0))
model <- score ~ arm
if (!is.null(x$block)) {
  d$block <- factor(x$block)
  model <- score ~ arm | block
}
if (paired) {
  paired_data <- transform(d, score = score - 1)
}

# Force the shift algorithm. Neither coin call reuses a fitted distribution.
methods_to_time <- list(
  fastRI = function() {
    exact_tail(x$score, x$z, x$block)
  },
  coin = function() {
    fit <- independence_test(model, data = d, teststat = "scalar",
                             alternative = "greater", distribution = exact("shift"))
    as.numeric(pvalue(fit))
  }
)
if (paired) {
  methods_to_time$paired <- function() {
    fit <- symmetry_test(model, data = paired_data, paired = TRUE,
                         teststat = "scalar", alternative = "greater",
                         distribution = exact("shift"))
    as.numeric(pvalue(fit))
  }
}

# For the separate storage comparison only, hold everything except
# the space available to the two arrays fixed.
if (mode == "storage") {
  methods_to_time <- list(
    array = methods_to_time$fastRI,
    map = function() {
      exact_tail(x$score, x$z, x$block, max_array_bytes = 0)
    }
  )
  paired <- FALSE
  mode <- "time"
}

if (mode != "time") {
  # Record one complete call per process. The baseline has the same loaded
  # packages and prepared inputs but makes no call.
  p <- NA_real_
  if (mode != "baseline") {
    p <- methods_to_time[[mode]]()
    stopifnot(is.finite(p), abs(p/target - 1) < 1e-10)
  }
  writeLines(sprintf("%.17g", p), out)
  quit(save = "no", status = 0)
}

measure <- function(method, calls) {
  f <- methods_to_time[[method]]
  values <- numeric(calls)
  invisible(gc())
  start <- proc.time()
  for (i in seq_len(calls)) {
    values[i] <- f()
  }
  delta <- proc.time() - start
  stopifnot(all(is.finite(values)), all(abs(values/target - 1) < 1e-10))
  c(seconds = unname(delta["elapsed"]),
    cpu = sum(delta[c("user.self", "sys.self")]), p = values[1])
}

# Use enough calls to resolve submillisecond differences. Choose the count
# once per method, based on a warmed-up pilot, before rotating the order.
repeats <- vapply(names(methods_to_time), function(method) {
  invisible(measure(method, 2L))
  k <- 1L
  repeat {
    elapsed <- measure(method, k)["cpu"]
    if (elapsed >= 0.02 || k >= 1024L) {
      break
    }
    k <- 2L * k
  }
  as.integer(max(2, min(8192, ceiling(k * 0.08 / max(elapsed, 0.001)))))
}, integer(1))
orders <- if (paired) {
  list(1:3, 3:1, c(2, 3, 1), c(1, 3, 2), c(3, 1, 2), c(2, 1, 3))
} else {
  rep(list(1:2, 2:1), 3)
}
results <- list()
for (trial in seq_along(orders)) {
  order <- names(methods_to_time)[orders[[trial]]]
  for (method in order) {
    calls <- repeats[[method]]
    value <- measure(method, calls)
    results[[length(results) + 1L]] <- data.frame(
      design, trial, position = match(method, order), method, calls,
      seconds = value[["seconds"]], cpu = value[["cpu"]], p = value[["p"]])
  }
}
write.csv(do.call(rbind, results), out, row.names = FALSE)
