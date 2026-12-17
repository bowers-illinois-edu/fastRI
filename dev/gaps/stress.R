# Adapted from dev/occupancy/designs.R.
# Adapted from dev/exact-switch/blocked.R. Combine two identical
# groups of four blocks. Keep each assignment when summing ties.
stress_design <- function(step, target) {
  n <- c(2, 4, 5, 6)
  k <- c(1, 3, 1, 2)
  j <- sequence(n)
  score <- step * (j - 3) + (j == 1)
  patterns <- Map(function(size, m) {
    combn(size, m, function(s) { as.integer(seq_len(size) %in% s) })
  }, n, k)
  choices <- expand.grid(lapply(patterns, function(G) { seq_len(ncol(G)) }))
  half <- do.call(rbind, Map(function(G, idx) { G[, idx, drop = FALSE] },
                             patterns, choices))
  values <- as.vector(crossprod(score, half))
  sums <- outer(values, values, "+")
  if (target == "cutoff") {
    # Include no more than 5% of assignments.
    # Use the next larger distinct value, preserving all ties.
    boundary <- sort(as.vector(sums), decreasing = TRUE)[floor(length(sums) / 20) + 1L]
    value <- min(sums[sums > boundary])
  } else {
    value <- max(sums) - (step - 1)
  }
  pos <- which(sums == value, arr.ind = TRUE)[1, ]
  z <- c(half[, pos[1]], half[, pos[2]])
  list(phase = "stress", target = target, y = rep(score, 2), z = z, b = rep(1:8, rep(n, 2)), p = mean(sums >= value))
}

stress_cases <- function() {
  out <- list()
  for (step in c(4, 16, 64, 256, 1024, 2048)) {
    for (target in c("near", "cutoff")) {
      out[[paste(step, target, sep = "_")]] <- stress_design(step, target)
    }
  }
  out
}

equal_bytes <- function() {
  make <- function(gaps) {
    half <- 0
    for (gap in gaps) { half <- c(half, half + gap) }
    p <- (1 + sum((table(half) / length(half))^2)) / 2
    list(phase = "stress", target = "center",
         y = as.vector(rbind(rep(gaps, 2), 0)), z = c(rep(1:0, 10), rep(0:1, 10)),
         b = rep(1:20, each = 2), p = as.numeric(p))
  }
  list(equal_jump = make(c(2^(0:8), 15872)),
       equal_similar = make(c(1637, rep(1638, 8), 1642)))
}
