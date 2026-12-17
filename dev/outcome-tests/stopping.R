# The caller supplies intervals valid at every look. This prototype
# checks the stopping decision only. Each q is one independent draw's
# contribution, possibly an average over dependent treatment reversals.
inspect_intervals <- function(q, intervals, cutoff, batch_size) {
  stopifnot(is.numeric(q), is.null(dim(q)), length(q) > 0,
            all(q >= 0 & q <= 1), is.matrix(intervals), is.numeric(intervals),
            nrow(intervals) == length(q), ncol(intervals) == 2,
            all(intervals >= 0 & intervals <= 1),
            all(intervals[, 1] <= intervals[, 2]),
            is.numeric(cutoff), length(cutoff) == 1, cutoff > 0, cutoff < 1,
            is.numeric(batch_size), length(batch_size) == 1,
            is.finite(batch_size), batch_size >= 1, batch_size == floor(batch_size))
  decision <- "unresolved"
  used <- length(q)
  for (first in seq(1, length(q), by = batch_size)) {
    idx <- first:min(first + batch_size - 1, length(q))
    # If the interval touches the cutoff, keep sampling. A later look
    # in this batch cannot override the first conclusive comparison.
    crossed <- which(intervals[idx, 2] < cutoff | intervals[idx, 1] > cutoff)
    if (length(crossed) > 0) {
      used <- idx[crossed[1]]
      decision <- if (intervals[used, 2] < cutoff) { "below" } else { "above" }
      break
    }
  }
  list(decision = decision, used = used, estimate = mean(q[seq_len(used)]),
       interval = intervals[used, ])
}
