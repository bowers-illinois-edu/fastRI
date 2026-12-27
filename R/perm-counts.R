# Convert integer statistics to doubles before taking differences.
# Drop names and dimensions so they cannot propagate to the counts.
perm_statistic <- function(statistic, outcome, z) {
  value <- statistic(outcome, z)
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value)) {
    stop("The statistic must return one finite number.", call. = FALSE)
  }
  as.double(value)
}

perm_counts <- function(draw, outcome, treatment, statistic, alternative,
                        center, nperm) {
  observed <- tryCatch(perm_statistic(statistic, outcome, treatment),
    error = function(e) {
      stop("Observed assignment: ", conditionMessage(e), call. = FALSE)
    })

  # On the lower tail compare negated values. For two-sided tests
  # only a distance exceeding the double range needs rescaling.
  lower <- alternative == "less"
  two <- alternative == "two.sided"
  target <- observed
  if (lower) { target <- -observed }
  if (two) {
    center <- as.double(center)
    scale <- if (is.finite(observed - center)) { 1 } else { 2 }
    target <- abs(observed / scale - center / scale)
  }

  # The observed assignment occurs somewhere in the exact sequence.
  # Only Monte Carlo needs an extra comparison outside that sequence.
  exact <- is.null(nperm)
  found <- FALSE
  strict <- 0
  ties <- if (exact) { 0 } else { 1 }
  seen <- 0
  repeat {
    batch <- draw()
    if (is.null(batch)) { break }
    values <- numeric(ncol(batch))
    # One error handler per batch. Failure must identify the position
    # across all batches, including a short final batch.
    tryCatch({
      for (j in seq_along(values)) {
        z <- batch[, j]
        if (exact && !found && identical(z, treatment)) {
          values[j] <- observed
          found <- TRUE
        } else {
          values[j] <- perm_statistic(statistic, outcome, z)
        }
      }
    }, error = function(e) {
      what <- if (exact) { "Assignment " } else { "Draw " }
      stop(what, seen + j, ": ", conditionMessage(e), call. = FALSE)
    })
    batch <- NULL
    if (lower) { values <- -values }
    if (two) { values <- abs(values / scale - center / scale) }
    strict <- strict + sum(values > target)
    ties <- ties + sum(values == target)
    seen <- seen + length(values)
  }
  if (exact && !found) {
    stop("Enumeration omitted the observed assignment.", call. = FALSE)
  }
  if (!exact && seen != nperm) {
    stop("The number of draws differs from `nperm`.", call. = FALSE)
  }
  total <- if (exact) { seen } else { seen + 1 }
  list(statistic = observed, p.value = (strict + ties) / total,
       more.extreme = strict, ties = ties, total = total)
}
