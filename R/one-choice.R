# Within the only randomized stratum each unit is equally likely
# to be the lone treated unit or the lone control. Fixed strata add
# the same constant to every sum. Ignore them before any rounding.
.one_choice_tail <- function(x, z, alternative) {
  if (sum(z) == 1) {
    observed <- which(z == 1)
  } else {
    # The treated sum is a constant minus the control's score.
    x <- -x
    observed <- which(z == 0)
  }
  if (alternative == "greater") { return(mean(x >= x[observed])) }
  if (alternative == "less") { return(mean(x <= x[observed])) }
  .one_choice_two_sided(x, observed)
}

.one_choice_two_sided <- function(x, observed) {
  n <- as.double(length(x))
  # Compare x[j] with 2 * mean(x) - x[observed]. Rounding that
  # boundary to a stored score can add or remove a whole group of ties.
  compare <- function(j) {
    weights <- rep(-2, n)
    weights[observed] <- weights[observed] + n
    weights[j] <- weights[j] + n
    .reflected_sign(x, weights, rep(n, n))
  }

  # At the mean we include every choice. Otherwise orient the
  # scores so the observed score lies strictly above the mean.
  side <- compare(observed)
  if (side == 0) { return(1) }
  if (side < 0) { x <- -x }

  # Include all ties at the observation. Among the remaining scores
  # find the last one at or below the opposite boundary. Each exact
  # comparison uses all scores, so search by halves.
  below <- which(x < x[observed])
  upper_count <- n - length(below)
  below <- below[order(x[below])]

  # Compare a tied score only once. Its last position in sorted
  # order counts everyone at or below that score, including all ties.
  # Adjacent comparisons take one pass even for evenly spaced scores
  # that are slow to group with a hash table.
  sorted <- x[below]
  ends <- which(c(sorted[-1L] != sorted[-length(sorted)], TRUE))
  lo <- 0
  hi <- length(ends) + 1
  while (hi - lo > 1) {
    mid <- floor((lo + hi) / 2)
    if (compare(below[ends[mid]]) <= 0) { lo <- mid } else { hi <- mid }
  }
  lower_count <- if (lo == 0) { 0 } else { ends[lo] }
  (upper_count + lower_count) / n
}
