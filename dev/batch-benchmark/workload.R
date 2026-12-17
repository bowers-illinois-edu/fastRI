# Use identical Wilcoxon scores for both calculations. Even for one
# million units the sum is below 2^53 so the two pieces can be recombined
# exactly for a comparison across all draws.
rank_sum_function <- function(n, method) {
  if (method == "whole") {
    scores <- whole_scores(n)
    return(function(z) {
      parts <- unclass(whole_sums(z, scores))
      parts[, 1] + whole_base * parts[, 2]
    })
  }
  ranks <- as.double(seq_len(n))
  function(z) { as.vector(crossprod(z, ranks)) }
}

run_draws <- function(n, draws, size, method) {
  next_batch <- complete_randomization_batches(n, n / 2, draws, size)
  if (method == "draw") {
    while (!is.null(next_batch())) {
      # Discard each batch to measure generation alone.
    }
    return(NULL)
  }
  score <- rank_sum_function(n, method)
  # The observed treated units have the even ranks. Count the observed
  # assignment once in addition to the independent random draws.
  observed <- sum(seq(2, n, by = 2))
  sums <- numeric(draws)
  done <- 0
  while (done < draws) {
    values <- score(next_batch())
    sums[done + seq_along(values)] <- values
    done <- done + length(values)
  }
  stopifnot(done == draws)
  list(sums = sums, p = (1 + sum(sums >= observed)) / (1 + draws))
}
