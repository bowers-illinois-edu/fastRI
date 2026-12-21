# Run with Rscript --vanilla dev/verify-exact-linear-tail.R from fastRI.
# For each layout let every possible vector be the observed treatment.
# Group by the counts induced by that vector, independently of fastRI's
# code for grouping units into strata. No random draws enter this check.
devtools::load_all()

assignments <- as.matrix(expand.grid(rep(list(0:1), 9)))
score <- c(0, 3, -5, 2, -1, 3, 0, 7, -1)
sums <- drop(assignments %*% score)
layouts <- list(complete = rep(1, 9),
                mixed = c(1, 2, 3, 1, 2, 3, 2, 3, 3),
                fixed = c(1, 2, 2, 2, 3, 2, 2, 2, 2))
for (layout in names(layouts)) {
  block <- layouts[[layout]]
  counts <- assignments %*% outer(block, unique(block), "==")
  reference <- split(seq_along(sums), interaction(as.data.frame(counts), drop = TRUE))
  for (lower in c(FALSE, TRUE)) {
    actual <- apply(assignments, 1, function(z) {
      .exact_linear_tail(score, z, block, lower.tail = lower)
    })
    expected <- numeric(length(sums))
    for (rows in reference) {
      # The last rank in each tie includes every tied assignment.
      ordered <- if (lower) { sums[rows] } else { -sums[rows] }
      expected[rows] <- rank(ordered, ties.method = "max") / length(rows)
    }
    worst <- max(abs(actual - expected))
    print(data.frame(layout, lower, designs = length(reference),
                     assignments = length(actual), max_error = worst))
    stopifnot(worst < 1e-12)

    # Count the qualifying assignments before taking logs. This also
    # tests the strict complement used for probabilities close to one.
    for (budget in c(0, 2^21)) {
      lp <- apply(assignments, 1, function(z) {
        exact_linear_tail(score, z, block, lower.tail = lower, log.p = TRUE,
                          max_array_bytes = budget)
      })
      max_log_error <- max(abs(lp - log(expected)))
      print(data.frame(layout, lower, budget, max_log_error))
      stopifnot(all(is.finite(lp)), all(lp <= 0), max_log_error < 1e-12)
    }
  }
}

# Even with both members eligible, a tied pair contributes the same
# amount on every assignment. It must leave an interior tail unchanged.
for (block in list(c(1, 1, 1, 1, 2, 2), c(2, 2, 2, 2, 1, 1))) {
  for (lower in c(FALSE, TRUE)) {
    p <- .exact_linear_tail(c(1, 2, 3, 4, 4, 4), c(1, 0, 0, 1, 0, 1),
                            block, lower.tail = lower)
    stopifnot(abs(p - 4/6) < 1e-12)
  }
}
