source("R/assignment-batches.R")
source("R/complete-randomization.R")

# Separate the benefit of smaller matrices from any gain due to changing
# the generator. In all cases RIQITE adds and compares the same scores.
analyze <- function(n, draws, method, size = NULL) {
  z <- as.numeric(seq_len(n) %% 2 == 0)
  m <- sum(z)
  y <- sqrt(seq_len(n))
  statistic <- list(name = "Stephenson", s = 10)
  score <- RIQITE::whole_scores(n, statistic)
  if (method == "native") {
    sums <- RIQITE::null_dist(n, m, statistic, score = score, nperm = draws)
  } else {
    stopifnot(method %in% c("split", "fastperm"))
    if (is.null(size)) {
      next_batch <- complete_randomization_batches(n, m, draws)
      size <- max(1, floor(1e6 / n))
    } else {
      next_batch <- complete_randomization_batches(n, m, draws, batch_size = size)
    }
    pieces <- lapply(seq.int(1, draws, by = size), function(first) {
      count <- min(size, draws - first + 1)
      if (method == "split") {
        return(RIQITE::null_dist(n, m, statistic, score = score, nperm = count))
      }
      batch <- next_batch()
      stopifnot(ncol(batch) == count)
      RIQITE::null_dist(n, m, statistic, score = score, Z.perm = batch)
    })
    sums <- do.call(c, pieces)
    pieces <- NULL
  }
  # Reuse the same distribution for the test of the largest effect and
  # the lower confidence limits for all ranks.
  p <- RIQITE::pval_quantile(z, y, k = n, c = 0, method.list = statistic,
                             score = score, stat.null = sums, nperm = draws)
  ci <- RIQITE::ci_quantile(z, y, method.list = statistic, score = score,
                            stat.null = sums, nperm = draws)
  list(p = p, lower = ci$lower, sums = sums)
}
