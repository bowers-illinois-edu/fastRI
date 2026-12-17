# Adapted from dev/exact-switch/blocked.R. Combine two identical
# groups of four blocks. Keep each assignment when summing ties.
unequal <- function(kind, target, phase) {
  if (phase == "training") {
    n <- c(2, 3, 5, 6)
    k <- c(1, 2, 2, 4)
    step <- 1000
  } else {
    n <- c(2, 4, 4, 7)
    k <- c(1, 1, 3, 2)
    step <- 400
  }
  j <- sequence(n)
  score <- switch(kind, ranks = j - 3, tied = (j - 1) %/% 2 - 1,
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
  list(phase = phase, y = rep(score, 2), z = z, b = rep(1:8, rep(n, 2)), p = mean(sums >= value))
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
  list(phase = phase, y = 32 * seq_len(n) + 1, z = z, b = rep(1L, n),
       p = pwilcox(loss, k, n - k))
}

designs <- function() {
  out <- list()
  for (n in c(64, 128, 80, 96, 112)) {
    phase <- if (n %in% c(64, 128)) { "training" } else { "validation" }
    k <- switch(as.character(n), "80" = 24L, "112" = 70L, n / 2)
    for (target in c("1", "32", "128", "cutoff")) {
      out[[paste(n, k, target, sep = "_")]] <- ranks(n, k, target, phase)
    }
  }
  for (phase in c("training", "validation")) {
    for (kind in c("ranks", "tied", "spread")) {
      for (target in c("maximum", "cutoff")) {
        out[[paste(phase, kind, target, sep = "_")]] <- unequal(kind, target, phase)
      }
    }
  }
  out
}
