# Repeat the same four blocks twice. Build 900 assignments for one
# half, then combine two halves in all possible ways before timing.
trial_design <- function(kind, target) {
  n <- c(2, 3, 5, 6)
  k <- c(1, 2, 2, 4)
  j <- sequence(n)
  score <- switch(kind, ranks = j - 3, tied = (j - 1) %/% 2 - 1,
                  spread = 1000 * (j - 3) + (j == 1))
  patterns <- Map(function(size, m) {
    combn(size, m, function(s) { as.integer(seq_len(size) %in% s) })
  }, n, k)
  choices <- expand.grid(lapply(patterns, function(G) { seq_len(ncol(G)) }))
  half <- do.call(rbind, Map(function(G, idx) { G[, idx, drop = FALSE] },
                             patterns, choices))
  values <- as.vector(crossprod(score, half))
  sums <- outer(values, values, "+")
  if (target == "cutoff") {
    # The 40,501st largest sum would include too many assignments.
    # Use the next larger distinct value, preserving all ties.
    boundary <- sort(as.vector(sums), decreasing = TRUE)[40501]
    value <- min(sums[sums > boundary])
  } else {
    value <- max(sums)
  }
  pos <- which(sums == value, arr.ind = TRUE)[1, ]
  z <- c(half[, pos[1]], half[, pos[2]])
  list(y = rep(score, 2), z = z, b = rep(1:8, rep(n, 2)), p = mean(sums >= value))
}

run_blocked <- function(d, name) {
  at <- switch(name, map = 0L, arrays = 0L, narrow = -1L)
  budget <- if (name == "map") { 0 } else { 2^24 }
  switch_tail(d$y, d$z, d$b, at = at, budget = budget)
}
