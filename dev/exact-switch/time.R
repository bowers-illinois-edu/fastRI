# All methods use the same reduction and validation in the private probe.
library(fastRI)
source("methods.R")
args <- commandArgs(TRUE)
host <- args[1]
phase <- args[2]
stopifnot(phase %in% c("switch", "narrow"))
stopifnot(host %in% c("laptop", "koelsch"))
methods <- c(map = 0L, arrays = 0L, after16 = 16L, after64 = 64L,
             after256 = 256L, after1024 = 1024L)
if (phase == "narrow") {
  methods <- c(map = 0L, arrays = 0L, narrow = -1L)
}
output <- list()

for (n in c(64L, 128L)) {
  m <- n %/% 2L
  y <- 32 * seq_len(n) + 1
  top <- (m + 1L):n
  cutoff <- if (n == 64L) { 21:52 } else { c(38:75, 77:102) }
  cases <- list(extreme = c(m, top[-1]), loss16 = c(m + 1 - 16, top[-1]),
                loss32 = c(m + 1 - 32, top[-1]), loss128 = top - 128 / m,
                loss256 = top - 256 / m, cutoff = cutoff)
  for (scenario in names(cases)) {
    ranks <- cases[[scenario]]
    z <- as.integer(seq_len(n) %in% ranks)
    stopifnot(sum(z) == m)
    loss <- sum(top) - sum(ranks)
    p <- pwilcox(loss, m, m)
    # Check the actual observed assignment independently of our formula.
    original <- fastRI:::.exact_linear_tail(y, z)
    stopifnot(p > 0, abs(original / p - 1) < 1e-10)
    for (name in names(methods)) {
      budget <- if (name == "map") { 0 } else { 2^24 }
      check <- switch_tail(y, z, at = methods[[name]], budget = budget)
      stopifnot(abs(check$p / p - 1) < 1e-10)
      if (name == "map") { peak <- check$peak }
      stopifnot(check$peak == peak)
    }
    # Rotate to put each method in each position exactly once per case.
    calls <- if (loss <= 32) { 25L } else if (n == 64L) { 5L } else { 1L }
    for (trial in 1:6) {
      order <- names(methods)[(seq_along(methods) + trial - 2L) %% length(methods) + 1L]
      for (name in order) {
        at <- methods[[name]]
        budget <- if (name == "map") { 0 } else { 2^24 }
        start <- Sys.time()
        for (i in seq_len(calls)) {
          fit <- switch_tail(y, z, at = at, budget = budget)
        }
        seconds <- as.numeric(difftime(Sys.time(), start, units = "secs")) / calls
        moved <- at > 0 && peak >= at
        allocated <- moved || name %in% c("arrays", "narrow")
        if (name == "narrow") {
          stopifnot(fit$bytes == 2 * (m + 1) * (loss + 1) * .Machine$sizeof.longdouble)
        }
        stopifnot(abs(fit$p / p - 1) < 1e-10, fit$peak == peak,
                  fit$moves == as.integer(moved), (fit$bytes > 0) == allocated,
                  fit$bytes <= budget, fit$transferred <= peak, seconds > 0)
        output[[length(output) + 1L]] <- data.frame(
          host, n, scenario, loss, p, trial, name, calls, seconds,
          peak, bytes = fit$bytes, moves = fit$moves, transferred = fit$transferred,
          relative_error = abs(fit$p / p - 1))
      }
    }
    message(n, " ", scenario)
  }
}
write.csv(do.call(rbind, output), paste0(host, "-", phase, ".csv"), row.names = FALSE)
message("finished")
