source("study.R")
source("layout.R")
args <- commandArgs(TRUE)
host <- args[1]
session <- as.integer(args[2])
pid <- Sys.getpid()
output <- paste0(host, "-", session, ".csv")
stopifnot(host %in% c("laptop", "koelsch"), session %in% 1:2, !file.exists(output))
ds <- read_cases("scores.csv")
configs <- expand.grid(layout = c("full", "small"), reduced = c(FALSE, TRUE),
                       stringsAsFactors = FALSE)

measure <- function(key) {
  d <- ds[[key]]
  calls <- if (length(d$z) > 100) { 1L } else if (startsWith(key, "both")) { 5L } else { 24L }
  rows <- list()
  invisible(gc())
  # Rotate all four choices once per position every four rounds.
  # Reverse their order in the other half and swap the halves on repeat.
  for (trial in 0:8) {
    budgets <- if (trial %% 2) { c(2^21, 2^24) } else { c(2^24, 2^21) }
    base <- if ((trial > 4) == (session == 1)) { 3:0 } else { 0:3 }
    ids <- (base + trial) %% 4 + 1
    for (order in 1:2) {
      budget <- budgets[order]
      for (position in 1:4) {
        idx <- ids[position]
        layout <- configs$layout[idx]
        reduced <- configs$reduced[idx]
        reps <- if (trial == 0) { 1L } else { calls }
        results <- vector("list", reps)
        start <- Sys.time()
        for (j in seq_len(reps)) {
          results[[j]] <- evaluate(d, layout, reduced, budget)
        }
        elapsed <- as.numeric(difftime(Sys.time(), start, units = "secs"))
        f <- results[[1]]
        stopifnot(all(vapply(results, identical, logical(1), f)),
                  abs(f$p.value / d$p - 1) < 1e-11, f$array_bytes <= budget)
        if (trial == 0) { next }
        rows[[length(rows) + 1L]] <- data.frame(
          host, session, pid, case = key, trial, phase = "timed", order, budget,
          position, layout, reduced, storage = f$storage, bytes = f$array_bytes,
          p = f$p.value, calls, elapsed, seconds = elapsed / calls)
      }
    }
  }
  message(key)
  do.call(rbind, rows)
}
x <- do.call(rbind, lapply(names(ds), measure))
write.csv(x, output, row.names = FALSE)
