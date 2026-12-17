# Enumerate each site separately. For two sites, count how many sums in
# the second reach the target for each sum in the first. Retain multiplicity.
reference_tail <- function(y, z, b) {
  sums <- lapply(split(seq_along(z), b), function(i) {
    colSums(combn(y[i], sum(z[i])))
  })
  obs <- sum(y * z)
  if (length(sums) == 1L) { return(mean(sums[[1]] >= obs)) }
  stopifnot(length(sums) == 2L)
  count <- findInterval(sums[[1]] - obs, sort(-sums[[2]]))
  mean(count) / length(sums[[2]])
}

# For seven sites count all subsets by total, one teacher at a time.
# No pruning, score grouping, or subtraction of a nearly unit probability.
rank_tail <- function(y, z, b) {
  joint <- 1
  for (i in split(seq_along(z), b)) {
    m <- sum(z[i])
    size <- sum(y[i]) + 1
    ways <- matrix(0, size, m + 1)
    ways[1, 1] <- 1
    seen <- 0
    for (score in y[i]) {
      # Moving up one column includes this teacher. Read the previous
      # counts together so no teacher can contribute twice.
      rows <- seq_len(seen + 1)
      cols <- seq_len(m)
      ways[rows + score, cols + 1] <- ways[rows + score, cols + 1] +
        ways[rows, cols]
      seen <- seen + score
    }
    mass <- ways[, m + 1] / choose(length(i), m)
    stopifnot(abs(sum(mass) - 1) < 1e-12)
    prev <- joint
    joint <- numeric(length(prev) + size - 1)
    for (j in which(mass > 0)) {
      rows <- seq_along(prev) + j - 1
      joint[rows] <- joint[rows] + prev * mass[j]
    }
  }
  sum(joint[(sum(y * z) + 1):length(joint)])
}
