library(fastRI)
source("methods.R")
source("blocked.R")
host <- commandArgs(TRUE)[1]
stopifnot(host %in% c("laptop", "koelsch"))
methods <- c("map", "arrays", "narrow")
orders <- rbind(c(1, 2, 3), c(3, 2, 1), c(2, 3, 1), c(1, 3, 2),
                c(3, 1, 2), c(2, 1, 3))
out <- list()
for (kind in c("ranks", "tied", "spread")) {
  for (target in c("cutoff", "maximum")) {
    d <- trial_design(kind, target)
    for (name in methods) { invisible(run_blocked(d, name)) }
    calls <- if (kind == "spread") { 10L } else { 50L }
    for (trial in 1:6) {
      for (name in methods[orders[trial, ]]) {
        start <- Sys.time()
        for (i in seq_len(calls)) { fit <- run_blocked(d, name) }
        seconds <- as.numeric(difftime(Sys.time(), start, units = "secs")) / calls
        stopifnot(seconds > 0, abs(fit$p / d$p - 1) < 1e-11)
        out[[length(out) + 1L]] <- data.frame(host, kind, target, p = d$p,
          trial, name, calls, seconds, peak = fit$peak, bytes = fit$bytes,
          relative_error = abs(fit$p / d$p - 1))
      }
    }
  }
}
runs <- do.call(rbind, out)
write.csv(runs, paste0(host, "-blocked.csv"), row.names = FALSE)
print(aggregate(seconds ~ kind + target + name, runs, median), digits = 4)
message("finished")
