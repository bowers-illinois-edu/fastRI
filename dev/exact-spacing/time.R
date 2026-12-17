# Compare elapsed time including both sets of input checks in the
# prototype. Report the byte count for arrays only, not process memory.
library(fastRI)
source("spacing.R")
host <- commandArgs(TRUE)[1]
stopifnot(host %in% c("laptop", "koelsch"))
methods <- list(original = function(y, z) {
  fastRI:::.exact_linear_tail(y, z, diagnostics = TRUE)
}, reduced = compressed_tail)
data <- list()
for (case in c("cutoff", "extreme")) {
  ranks <- if (case == "cutoff") { 21:52 } else { c(32, 34:64) }
  z <- as.integer(1:64 %in% ranks)
  p <- pwilcox(sum(ranks) - sum(1:32) - 1, 32, 32, lower.tail = FALSE)
  for (step in c(1, 8, 32, 2^32 + 1)) {
    y <- step * (1:64) + 1
    for (method in methods) { invisible(method(y, z)) }
    for (trial in 1:6) {
      order <- if (trial %% 2) { names(methods) } else { rev(names(methods)) }
      for (name in order) {
        f <- methods[[name]]
        reps <- if (case == "extreme") { 50L } else { 3L }
        invisible(gc())
        start <- Sys.time()
        for (i in seq_len(reps)) {
          fit <- f(y, z)
        }
        elapsed <- as.numeric(difftime(Sys.time(), start, units = "secs")) / reps
        stopifnot(is.finite(elapsed), elapsed > 0, abs(fit$p.value / p - 1) < 1e-10)
        data[[length(data) + 1L]] <- data.frame(host, case, step, trial, name, reps,
                                              elapsed, p, fit$p.value, fit$storage,
                                              fit$array_bytes)
      }
    }
  }
}
write.csv(do.call(rbind, data), "spacing.csv", row.names = FALSE)
message("finished")
