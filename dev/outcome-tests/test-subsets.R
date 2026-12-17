# These checks concern assignments only. No outcome enters the sampler.
# Run from the package root. The default run requires the future prototype.
check_subsets <- function(decode, make_batches) {
  # Every number must map to a different legal subset. We compare sets of
  # columns so we do not force the decoder to follow combn's ordering.
  # Eleven and twelve rows cross the proposed ten-row lookup boundary.
  for (n in c(4L, 10L, 11L, 12L)) {
    for (k in unique(c(1L, 2L, n %/% 2L, n - 1L))) {
      expected <- combn(n, k, function(rows) { as.numeric(seq_len(n) %in% rows) })
      actual <- decode(n, k, seq_len(ncol(expected)) - 1)
      stopifnot(identical(dim(actual), dim(expected)), all(actual %in% 0:1))
      # For n <= 12 the binary representation fits exactly in an R double.
      code <- 2^(seq_len(n) - 1)
      stopifnot(identical(sort(drop(code %*% actual)),
                          sort(drop(code %*% expected))))
    }
  }

  # R's ordinary integers cannot represent the largest subset numbers.
  # A conversion to 32 bits must not silently make two subsets identical.
  N <- 126410606437752
  ranks <- c(0, 1, 2^32, 2^32 + 1, N - 2, N - 1)
  edge <- decode(50L, 25L, ranks)
  stopifnot(all(dim(edge) == c(50, 6)), all(edge %in% 0:1),
            all(colSums(edge) == 25), ncol(unique(edge, MARGIN = 2)) == 6)
  for (bad in c(-1, 0.5, N, NA_real_, Inf)) {
    stopifnot(inherits(try(decode(50L, 25L, bad), silent = TRUE), "try-error"))
  }

  # One uniform rank per block per assignment, with replacement across
  # draws. Interleave the blocks. The first factor level occurs second.
  block <- factor(rep(c("a", "b"), 50), levels = c("b", "a"))
  z <- rep(c(1, 1, 0, 0), 25)
  set.seed(901)
  ids <- matrix(sample.int(N, 2 * 37, replace = TRUE) - 1, nrow = 2)
  state <- .GlobalEnv$.Random.seed
  expected <- matrix(0, 100, 37)
  expected[block == "b", ] <- decode(50L, 25L, ids[1, ])
  expected[block == "a", ] <- decode(50L, 25L, ids[2, ])
  for (size in c(1L, 8L, 37L)) {
    set.seed(901)
    draw <- make_batches(z, block, 37L, size)
    for (start in seq.int(1, 37, by = size)) {
      last <- min(37, start + size - 1)
      stopifnot(identical(draw(), expected[, start:last, drop = FALSE]))
    }
    stopifnot(is.null(draw()), identical(.GlobalEnv$.Random.seed, state))
  }
}

# Check the reference counts even before a decoder is available.
# Two interleaved blocks of 50 require 74 independent ranks for 37 draws.
stopifnot(choose(50, 25) == 126410606437752)
set.seed(901)
ranks <- sample.int(choose(50, 25), 74, replace = TRUE) - 1
stopifnot(all(ranks >= 0), all(ranks < choose(50, 25)), any(ranks > 2^32))
for (k in 0:6) {
  # Sum over possible treatment counts in the first ten of twelve rows.
  stopifnot(sum(choose(10, 0:k) * choose(2, k:0)) == choose(12, k))
}

if (!("--reference-only" %in% commandArgs(trailingOnly = TRUE))) {
  source("dev/outcome-tests/subsets.R")
  check_subsets(decode_subsets, subset_batches)
}
