library(fastRI)
source("occupancy.R")
source("designs.R")
host <- commandArgs(TRUE)[1]
chosen <- read.csv(paste0(host, "-chosen.csv"))
file <- paste0(host, "-budget.csv")
stopifnot(!file.exists(file))
runs <- list()
cases <- designs()
methods <- c("map", "array", "fraction", "count")
order0 <- c(0, 1, 3, 2)
for (case in names(cases)) {
  d <- cases[[case]]
  if (d$phase != "validation") { next }
  calls <- if (grepl("_(1|32)$|^validation_", case)) { 10L } else { 1L }
  ref <- occupancy(d$y, d$z, d$b, budget = 0)
  invisible(gc())
  for (trial in 0:8) {
    layouts <- if (trial %% 2 == 1) { c("small", "full") } else { c("full", "small") }
    for (layout in layouts) {
      first <- as.integer(layouts[1] == layout)
      narrow <- layout == "small"
      use <- chosen[chosen$host == host & chosen$layout == layout, ]
      stopifnot(nrow(use) == 1L)
      for (position in 1:4) {
        rule <- methods[(order0[position] + trial) %% 4L + 1L]
        ppm <- if (rule == "fraction") { as.numeric(sub("ppm", "", use$fraction)) } else { 0 }
        at <- if (rule == "count") { as.numeric(sub("count", "", use$count)) } else { 0 }
        budget <- if (rule == "map") { 0 } else { 2^21 }
        reps <- if (trial == 0) { 1L } else { calls }
        start <- Sys.time()
        for (i in seq_len(reps)) {
          f <- occupancy(d$y, d$z, d$b, ppm = ppm, at = at, narrow = narrow, budget = budget)
        }
        seconds <- as.numeric(difftime(Sys.time(), start, units = "secs")) / reps
        error <- abs(f$p / d$p - 1)
        stopifnot(identical(ref$p, f$p), error < 1e-9, seconds > 0, f$bytes <= budget)
        if (trial == 0) { next }
        runs[[length(runs) + 1L]] <- data.frame(host, case, phase = d$phase, layout,
          trial, first, position, rule, calls, seconds, error, moved = f$moves, bytes = f$bytes)
      }
    }
  }
  message(case)
}
write.csv(do.call(rbind, runs), file, row.names = FALSE)
message("finished")
