source("study.R")
source("predict.R")
host <- commandArgs(TRUE)[1]
stopifnot(host %in% c("laptop", "koelsch"), !file.exists(paste0(host, ".csv")))
ds <- read_cases("scores.csv")
budget <- 2^24
configs <- list(map = settings("map"), small = settings("small"))

measure <- function(id) {
  d <- ds[[id]]
  info <- compute(d$y, d$z, d$b, FALSE, configs$map, budget)
  rules <- if (info$method == "none" || info$small > budget) { "map" } else { names(configs) }
  # Both storage choices use the same repetition count. Do one warmup
  # per choice before starting, especially for short individual calls.
  calls <- if (length(d$z) > 100) { 1L } else if (startsWith(id, "both")) { 8L } else { 48L }
  rows <- list()
  for (rule in rules) {
    f <- compute(d$y, d$z, d$b, FALSE, configs[[rule]], budget)
    stopifnot(abs(f$p / d$p - 1) < 1e-11)
  }
  invisible(gc())
  for (trial in 1:8) {
    sequence <- if (trial %% 2 == 1) { rules } else { rev(rules) }
    for (position in seq_along(sequence)) {
      rule <- sequence[position]
      config <- configs[[rule]]
      runs <- vector("list", calls)
      start <- Sys.time()
      for (i in seq_len(calls)) {
        runs[[i]] <- compute(d$y, d$z, d$b, FALSE, config, budget)
      }
      seconds <- as.numeric(difftime(Sys.time(), start, units = "secs")) / calls
      f <- runs[[1]]
      expected <- if (info$method == "none") { "none" } else { rule }
      stopifnot(all(vapply(runs, identical, logical(1), f)), f$method == expected,
                abs(f$p / d$p - 1) < 1e-11, f$bytes <= budget, seconds > 0)
      rows[[length(rows) + 1]] <- data.frame(
        host, case = id, rule, budget, trial, position, calls, seconds,
        p = f$p, small = f$small, bytes = f$bytes, method = f$method, peak = f$peak)
    }
  }
  message(id)
  do.call(rbind, rows)
}
x <- do.call(rbind, lapply(names(ds), measure))
write.csv(x, paste0(host, ".csv"), row.names = FALSE)
