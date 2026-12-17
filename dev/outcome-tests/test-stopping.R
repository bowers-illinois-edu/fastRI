# Test how we use a sequence of intervals, independently of how we
# construct it. These are synthetic endpoints, not confidence guarantees.
# We use a strict p < 0.05 decision in this example and avoid equality
# at the cutoff. Each row represents one independent assignment.
q <- c(0, 1/4, 0, 0, 1/2)
undecided <- cbind(lower = rep(0, 5), upper = rep(1, 5))
below <- above <- undecided
below[3:5, 2] <- 0.04
above[4:5, 1] <- 0.06
stopifnot(sum(q) == 3/4, mean(q) == 0.15,
          identical(which(below[, 2] < 0.05), 3:5),
          identical(which(above[, 1] > 0.05), 4:5))

if (!("--reference-only" %in% commandArgs(trailingOnly = TRUE))) {
  source("dev/outcome-tests/stopping.R")
  # Stop on the first conclusive interval, even inside a batch. The
  # last draw must not enter the reported mean if we stopped earlier.
  for (size in c(1L, 2L, 5L)) {
    reject <- inspect_intervals(q, below, cutoff = 0.05, batch_size = size)
    retain <- inspect_intervals(q, above, cutoff = 0.05, batch_size = size)
    open <- inspect_intervals(q, undecided, cutoff = 0.05, batch_size = size)
    stopifnot(reject$decision == "below", reject$used == 3,
              reject$estimate == mean(q[1:3]),
              retain$decision == "above", retain$used == 4,
              retain$estimate == mean(q[1:4]),
              open$decision == "unresolved", open$used == 5,
              open$estimate == mean(q))
    # A stopped estimate is not automatically a valid test p-value.
    stopifnot(is.null(reject$p.value), is.null(retain$p.value),
              is.null(open$p.value))
  }
}
