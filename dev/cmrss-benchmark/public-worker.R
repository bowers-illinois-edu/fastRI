# Run one complete analysis per process so memory from the preceding
# analysis cannot enter the current peak.
source("dev/cmrss-benchmark/public.R")
stopifnot(requireNamespace("CMRSS"), requireNamespace("RIQITE"))
args <- commandArgs(TRUE)
engine <- args[1]
seed <- as.integer(args[2])
folder <- args[3]
label <- engine
limits <- NULL
min_p <- NULL
share <- NULL
observed <- NULL
order_methods <- c("repeat-sort", "reuse-order")
sum_methods <- c("separate-sums", "joint-sums", order_methods)
tail_search <- c("r-tail", "cpp-tail", sum_methods)
keep_sampler <- engine %in% c("native", "cmrss") && length(args) == 4L
if (keep_sampler) {
  # Load the same code in both processes, but leave the installed
  # cmrss() and every function it calls untouched for the baseline.
  label <- args[4]
  stopifnot(label == if (engine == "native") { "current-cmrss" } else { "revised-cmrss" })
  source("dev/cmrss-benchmark/whole-tail.R")
  source("dev/cmrss-benchmark/joint-observed.R")
  source("dev/cmrss-benchmark/treated-order.R")
  if (engine == "cmrss") {
    limits <- ordered_limits
    min_p <- ordered_min_p
    share <- cpp_share
    observed <- joint_observed
  }
} else if (length(args) == 4L) {
  # Give both processes the same setup and choose the search before
  # timing. For the original three-argument benchmark nothing is patched.
  label <- args[4]
  stopifnot(engine == "direct",
            label %in% c("original", "reuse", "separate", "shared", tail_search))
  source("dev/cmrss-benchmark/endpoints.R")
  if (label != "original") {
    limits <- endpoint_limits
  }
  if (label %in% c("separate", "shared", tail_search)) {
    source("dev/cmrss-benchmark/shared-ranks.R")
    if (label != "separate") {
      min_p <- shared_min_p
    }
  }
  if (label %in% tail_search) {
    # Both versions share ranks and load the library outside the timer.
    source("dev/cmrss-benchmark/whole-tail.R")
    if (label != "r-tail") {
      share <- cpp_share
    }
  }
  if (label %in% sum_methods) {
    # Both methods use the identical C++ search on each score.
    source("dev/cmrss-benchmark/joint-observed.R")
    if (label != "separate-sums") {
      min_p <- joint_min_p
      observed <- joint_observed
    }
  }
  if (label %in% order_methods) {
    # Both workers compile the same private functions before timing.
    source("dev/cmrss-benchmark/treated-order.R")
    if (label == "reuse-order") {
      limits <- ordered_limits
      min_p <- ordered_min_p
    }
  }
}
stem <- file.path(folder, paste(seed, label, sep = "-"))

# Reproduce example_data(500) from analysis.R without sourcing old
# versions of the fastRI functions into this R process.
n <- 500L
B <- 10000L
set.seed(314)
z <- as.numeric(seq_len(n) %in% sample.int(n, n / 2))
data <- data.frame(z = z, y = rnorm(n) + z)
set.seed(seed)
elapsed <- system.time({
  out <- public_analysis(data, B, engine, limits = limits, min_p = min_p,
                         share = share, observed = observed)
})[["elapsed"]]
state <- .Random.seed

# The cross-platform runner measures peak memory when the process exits.
# Keep the original Linux measurement for the earlier comparisons.
peak <- NA_real_
if (!keep_sampler && !label %in% tail_search) {
  line <- grep("^VmHWM:", readLines("/proc/self/status"), value = TRUE)
  peak <- as.numeric(strsplit(line, "[[:space:]]+")[[1]][2]) / 1024
  stopifnot(peak > 0)
}
fit <- out$fit
stopifnot(fit$test$k == 475, is.finite(fit$test$p.value),
          nrow(fit$bounds) == n, !anyNA(fit$bounds$lower),
          any(is.finite(fit$bounds$lower)))
null_seconds <- NA_real_
if (engine != "native") {
  stopifnot(identical(as.numeric(out$counts), rep(250, 4)),
            length(out$seconds) == 4, length(out$side_p) == 2,
            fit$test$p.value == min(1, 2 * min(out$side_p)))
  null_seconds <- sum(out$seconds)
}
result <- list(test = fit$test, bounds = fit$bounds, side_p = out$side_p,
               state = state)
path <- paste0(stem, ".rds")
saveRDS(result, path, version = 2, compress = FALSE)
row <- data.frame(seed, engine, n, draws_per_call = B, elapsed, null_seconds,
                  peak_mib = peak, p = fit$test$p.value,
                  finite = sum(is.finite(fit$bounds$lower)),
                  md5 = unname(tools::md5sum(path)))
if (keep_sampler) {
  row$method <- label
  row$lower_37 <- fit$bounds$lower[37]
  row$lower_475 <- fit$bounds$lower[475]
} else if (label %in% order_methods) {
  row$ordering <- label
} else if (label %in% sum_methods) {
  row$observed <- label
} else if (length(args) == 4L) {
  row$search <- label
}
write.csv(row, paste0(stem, ".csv"), row.names = FALSE)
print(row)
