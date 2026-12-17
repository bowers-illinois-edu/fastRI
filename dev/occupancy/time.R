library(fastRI)
source("occupancy.R")
source("designs.R")
source("analysis.R")
host <- commandArgs(TRUE)[1]
stopifnot(host %in% c("laptop", "koelsch"))
cases <- designs()
file <- paste0(host, ".csv")
stopifnot(!file.exists(file))
runs <- list()
# Rotate the starting method. Across ten rounds each ordered pair
# of distinct methods occurs once in adjacent positions.
order0 <- c(0, 1, 9, 2, 8, 3, 7, 4, 6, 5)
for (phase in c("training", "validation")) {
  for (case in names(cases)) {
    d <- cases[[case]]
    if (d$phase != phase) { next }
    # Repeat short calls so the timer resolution does not decide the winner.
    calls <- if (grepl("_[a-z]+_", case) || grepl("_(1|32)$", case)) { 10L } else { 1L }
    invisible(gc())
    for (layout in c("full", "small")) {
      narrow <- layout == "small"
      ref <- occupancy(d$y, d$z, d$b, budget = 0)
      direct <- occupancy(d$y, d$z, d$b, narrow = narrow, budget = 2^24)
      stopifnot(identical(ref$p, direct$p), direct$cells > 0)
      for (trial in 0:10) {
        for (position in 1:10) {
          rule <- rules[1L + (order0[position] + trial) %% 10L]
          ppm <- if (startsWith(rule, "ppm")) { as.numeric(sub("ppm", "", rule)) } else { 0 }
          at <- if (startsWith(rule, "count")) { as.numeric(sub("count", "", rule)) } else { 0 }
          budget <- if (rule == "map") { 0 } else { 2^24 }
          reps <- if (trial == 0) { 1L } else { calls }
          start <- Sys.time()
          for (i in seq_len(reps)) {
            f <- occupancy(d$y, d$z, d$b, ppm = ppm, at = at, narrow = narrow, budget = budget)
          }
          seconds <- as.numeric(difftime(Sys.time(), start, units = "secs")) / reps
          # The map peak is for checking the result only. The timed
          # method sees only the entries retained at the current step.
          trigger <- max(at, ceiling(direct$cells * ppm / 1e6))
          switched <- trigger > 0 && ref$peak >= trigger
          error <- abs(f$p / d$p - 1)
          stopifnot(identical(f$p, ref$p), f$peak == ref$peak, error < 1e-9,
                    f$moves == as.integer(switched), f$trigger == trigger,
                    f$bytes == direct$bytes * (switched || rule == "array"))
          if (trial == 0) { next }
          runs[[length(runs) + 1L]] <- data.frame(
            host, phase, case, layout, trial, position, rule, calls, seconds,
            p = d$p, error, cells = direct$cells, peak = ref$peak, trigger,
            moved = f$moves, entries = f$transferred, layer = f$layer, bytes = f$bytes)
        }
      }
    }
    message(case)
  }
  # Record the training choice before timing any validation case.
  if (phase == "training") {
    write.csv(selection(do.call(rbind, runs)), paste0(host, "-chosen.csv"), row.names = FALSE)
  }
}
x <- do.call(rbind, runs)
check_grid(x, cases)
write.csv(x, file, row.names = FALSE)
message("finished")
