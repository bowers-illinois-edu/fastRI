# The derivatives of the log moment generating function are the mean
# and variance under weights proportional to exp(theta * T). See
# docs/tail-theory.md. Computing them directly avoids choosing a
# difference step that can vanish when theta or the scores are large.
.tilted_block <- function(x, m, theta) {
  # Each position k+1 represents subsets of size k among the rows
  # seen so far. The empty subset starts with weight one.
  log_mass <- c(0, rep(-Inf, m))
  mu <- variance <- numeric(m + 1)
  for (i in seq_along(x)) {
    k <- seq_len(min(i, m))
    # A subset either omits this row or adds it to a smaller subset.
    # Form both probabilities directly to retain a small minority.
    omit <- log_mass[k + 1]
    take <- log_mass[k] + theta * x[i]
    p <- stats::plogis(take - omit)
    q <- stats::plogis(omit - take)
    with_row <- mu[k] + x[i]
    without_row <- mu[k + 1]
    gap <- with_row - without_row
    # The variance is the weighted within-case variance plus the
    # variance of the two case means.
    variance[k + 1] <- p * variance[k] + q * variance[k + 1] +
      (p * q * gap) * gap
    mu[k + 1] <- p * with_row + q * without_row
    log_mass[k + 1] <- .logaddexp(omit, take)
  }
  c(mu[m + 1], variance[m + 1])
}

.tilted_moments <- function(x, idx, mb, nb, theta) {
  values <- vapply(seq_along(idx), function(b) {
    if (mb[b] == 0) { return(c(0, 0)) }
    rows <- x[idx[[b]]]
    if (mb[b] == nb[b]) { return(c(sum(rows), 0)) }
    .tilted_block(rows, mb[b], theta)
  }, numeric(2))
  rowSums(values)
}
