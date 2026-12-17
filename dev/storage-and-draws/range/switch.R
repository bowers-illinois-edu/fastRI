# Candidate rules for this timing comparison only. For example, a
# lower limit of 32 and upper limit of 43 assign the 3/8 method to
# every tested smaller share from 32% through 43%, including both ends.
evaluate <- function(d, lower, upper) {
  share <- pmin(d$treated, 10000 - d$treated) / 100
  d$chosen <- ifelse(share < lower, d$direct,
                     ifelse(share <= upper, d$eighths, d$fair))
  d$best <- pmin(d$direct, d$eighths, d$fair)
  d$relative <- d$chosen / d$best
  d
}

compare_rules <- function(d) {
  # Choose on 10,000 assignments. Reserve the shorter timings to check
  # the same choice. Each ratio uses times on the same machine.
  long <- d[d$B == 10000, ]
  stopifnot(nrow(long) > 0)
  rows <- list()
  for (lower in 30:46) {
    for (upper in (lower - 1):45) {
      chosen <- evaluate(long, lower, upper)
      rows[[length(rows) + 1]] <- data.frame(
        lower, upper, worst = max(chosen$relative),
        average = mean(chosen$relative)
      )
    }
  }
  rules <- do.call(rbind, rows)
  # Report ties on worst delay. Order these by mean delay only.
  rules[order(rules$worst, rules$average), ]
}
