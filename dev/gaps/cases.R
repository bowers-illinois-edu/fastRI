# Adapted from dev/occupancy/designs.R.
# Adapted from dev/exact-switch/blocked.R. Combine two identical
# groups of four blocks. Keep each assignment when summing ties.
unequal <- function(kind, target, phase) {
  if (phase == "training") {
    n <- c(2, 3, 5, 6)
    k <- c(1, 2, 2, 4)
    step <- 1000
  } else {
    n <- c(2, 3, 4, 7)
    k <- c(1, 1, 3, 3)
    step <- 350
  }
  j <- sequence(n)
  score <- switch(kind, ranks = j - 3, tied = (j - 1) %/% 2 - 1,
                  jump = j - 3 + step * (j >= 4),
                  spread = step * (j - 3) + (j == 1))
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
    value <- max(sums)
  }
  pos <- which(sums == value, arr.ind = TRUE)[1, ]
  z <- c(half[, pos[1]], half[, pos[2]])
  list(phase = phase, target = target, y = rep(score, 2), z = z, b = rep(1:8, rep(n, 2)), p = mean(sums >= value))
}

# Move every treated rank down the same number of places, then
# shift the first few one more place to obtain the exact loss.
ranks <- function(n, k, target, phase) {
  loss <- if (target == "cutoff") {
    qwilcox(.05, k, n - k) - 1
  } else {
    as.numeric(target)
  }
  selected <- (n - k + 1):n - loss %/% k - (seq_len(k) <= loss %% k)
  z <- as.integer(seq_len(n) %in% selected)
  stopifnot(sum(z) == k, sum((n - k + 1):n) - sum(which(z == 1)) == loss)
  list(phase = phase, target = target, y = 32 * seq_len(n) + 1, z = z, b = rep(1L, n),
       p = pwilcox(loss, k, n - k))
}

# Each pair has a zero and a positive score. Both designs have
# the same maximum, observed sum, and dimensions after reduction.
pairs_case <- function(m, kind) {
  gaps <- if (kind == "powers") { 2^(0:(m - 1)) } else if (m == 8) {
    c(31, rep(32, 7))
  } else {
    c(101, rep(102, 8), 106)
  }
  stopifnot(length(gaps) == m, sum(gaps) == 2^m - 1)
  # By symmetry half the mass off the central tie is above it.
  half <- 0
  for (gap in gaps) { half <- c(half, half + gap) }
  p <- (1 + sum((table(half) / length(half))^2)) / 2
  list(phase = if (m == 8) { "training" } else { "validation" }, target = "center",
       y = as.vector(rbind(rep(gaps, 2), 0)), z = c(rep(1:0, m), rep(0:1, m)),
       b = rep(seq_len(2*m), each = 2), p = as.numeric(p))
}

cases <- function() {
  out <- list()
  for (n in c(64, 100, 72, 88, 108)) {
    phase <- if (n %in% c(64, 100)) { "training" } else { "validation" }
    k <- switch(as.character(n), "100" = 40L, "72" = 18L, "108" = 60L, n / 2)
    for (target in c("1", "32", "128", "cutoff")) {
      out[[paste(n, k, target, sep = "_")]] <- ranks(n, k, target, phase)
    }
  }
  for (phase in c("training", "validation")) {
    for (kind in c("ranks", "tied", "jump", "spread")) {
      for (target in c("maximum", "cutoff")) {
        out[[paste(phase, kind, target, sep = "_")]] <- unequal(kind, target, phase)
      }
    }
  }
  for (m in c(8, 10)) {
    for (kind in c("powers", "similar")) {
      out[[paste("pairs", 2*m, kind, sep = "_")]] <- pairs_case(m, kind)
    }
  }
  out
}
