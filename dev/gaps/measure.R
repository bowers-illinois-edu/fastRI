measure <- function(case, d, configs, budgets) {
  # Gather diagnostics separately. The selected rule must itself
  # compute all the predictors it needs inside the timed call.
  info <- predict_tail(d$y, d$z, d$b, rule = c(1, 0, 0), budget = 2^24)
  stopifnot(info$method == "map", info$gap > 0, abs(info$p / d$p - 1) < 1e-9)
  calls <- if (d$phase == "stress" || grepl("_(1|32|maximum)$", case) ||
               grepl("^(training|validation)_", case)) { 16L } else { 2L }
  initial <- if (length(configs) == 3) { c(0, 1, 2) } else { c(0, 1, 5, 2, 4, 3) }
  out <- list()
  invisible(gc())
  for (trial in 0:6) {
    order <- if (trial %% 2) { budgets } else { rev(budgets) }
    sequence <- if (length(configs) == 3 && trial > 3) { rev(initial) } else { initial }
    for (budget in order) {
      for (position in seq_along(sequence)) {
        rule <- names(configs)[(sequence[position] + trial) %% length(configs) + 1L]
        config <- configs[[rule]]
        reps <- if (trial == 0) { 1L } else { calls }
        start <- Sys.time()
        for (i in seq_len(reps)) {
          f <- compute(d$y, d$z, d$b, FALSE, config, budget)
        }
        seconds <- as.numeric(difftime(Sys.time(), start, units = "secs")) / reps
        error <- abs(f$p / d$p - 1)
        stopifnot(error < 1e-9, identical(f$p, info$p), seconds > 0,
                  f$bytes <= budget, f$small == info$small, f$full == info$full)
        if (trial == 0) { next }
        out[[length(out) + 1L]] <- data.frame(
          host, case, phase = d$phase, budget, trial, position, rule, calls,
          seconds, p = f$p, error, gap = info$gap, full = f$full, small = f$small,
          method = f$method, bytes = f$bytes, peak = f$peak)
      }
    }
  }
  message(case)
  do.call(rbind, out)
}
