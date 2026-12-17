source("analysis.R")
source("validation.R")
source("designs.R")
cases <- designs()
read_runs <- function(host) {
  x <- read.csv(paste0(host, ".csv"))
  stopifnot(all(x$host == host))
  check_grid(x, cases)
  chosen <- read.csv(paste0(host, "-chosen.csv"))
  stopifnot(isTRUE(all.equal(chosen, selection(x), check.attributes = FALSE)))
  v <- validation_cases(x, chosen)
  # Keep diagnostics for checking when the transfer happened. Only
  # training cases could enter the saved choice of rules.
  details <- merge(x[x$phase == "validation", ], chosen, by = c("host", "layout"))
  fields <- c("host", "layout", "case", "p", "peak", "cells", "entries", "layer", "trigger")
  selected <- unique(details[details$rule == details$fraction, fields])
  stopifnot(nrow(selected) == nrow(v))
  merge(v, selected, by = c("host", "layout", "case"))
}
v <- rbind(read_runs("laptop"), read_runs("koelsch"))
stopifnot(nrow(v) == 72, !anyDuplicated(v[c("host", "layout", "case")]))
cross <- merge(subset(v, host == "laptop"), subset(v, host == "koelsch"),
               by = c("layout", "case"))
stopifnot(nrow(cross) == 36, all(cross$cells.x == cross$cells.y),
          all(cross$peak.x == cross$peak.y), all(abs(cross$p.x / cross$p.y - 1) < 1e-9))
summary <- do.call(rbind, lapply(split(v, list(v$host, v$layout)), compare_cases))
write.csv(v, "validation.csv", row.names = FALSE)
write.csv(summary, "summary.csv", row.names = FALSE)
print(summary, row.names = FALSE, digits = 4)

# Second experiment. Use every case for elapsed time. When no array
# fits there is no choice to predict, so exclude it from accuracy.
budget_runs <- function(host) {
  x <- read.csv(paste0(host, "-budget.csv"))
  stopifnot(all(x$host == host), all(x$seconds > 0), nrow(x) == 18 * 2 * 8 * 4,
            all(table(x$case, x$layout, x$trial, x$rule) == 1),
            all(table(x$case, x$layout, x$position, x$rule) == 2),
            all(x$error < 1e-9), all(x$bytes <= 2^21))
  fixed <- data.frame(host, layout = c("small", "full"), fraction = "fraction", count = "count")
  result <- validation_cases(x, fixed)
  capacity <- unique(x[x$rule == "array", c("case", "layout", "bytes")])
  stopifnot(nrow(capacity) == nrow(result))
  merge(result, capacity, by = c("case", "layout"))
}
b <- rbind(budget_runs("laptop"), budget_runs("koelsch"))
stopifnot(nrow(b) == 72L)
recheck <- function(d) {
  ratios <- compare_cases(d)
  eligible <- compare_cases(d[d$bytes > 0, ])
  fields <- c("decided", "correct_count", "correct_fraction")
  ratios[fields] <- eligible[fields]
  ratios$fallbacks <- sum(d$bytes == 0)
  ratios
}
second <- do.call(rbind, lapply(split(b, list(b$host, b$layout)), recheck))
write.csv(b, "budget-validation.csv", row.names = FALSE)
write.csv(second, "budget-summary.csv", row.names = FALSE)
print(second, row.names = FALSE, digits = 4)
