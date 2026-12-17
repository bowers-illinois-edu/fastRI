# Development benchmark only. Compile once, outside the timed calls.
source("R/assignment-batches.R", local = TRUE)
Rcpp::sourceCpp("dev/block-benchmark/subsets.cpp", env = environment())

compiled_blocked_batches <- function(treatment, strata, nperm,
                                     batch_size = max(1, floor(1e6 / length(treatment)))) {
  n <- length(treatment)
  stopifnot(n > 0, n <= .Machine$integer.max, is.null(dim(treatment)),
            is.numeric(treatment) || is.logical(treatment), all(treatment %in% 0:1),
            length(strata) == n, is.atomic(strata), is.null(dim(strata)),
            !anyNA(strata), is_count(nperm))
  check_batch_size(batch_size)
  blocks <- split(seq_len(n), strata, drop = TRUE)
  counts <- vapply(blocks, function(rows) { as.integer(sum(treatment[rows])) }, 0L)
  widths <- lengths(blocks)
  varies <- counts > 0L & counts < widths
  # Fixed rows keep their labels without consuming random numbers.
  template <- as.numeric(treatment)
  rows <- unlist(blocks[varies], use.names = FALSE)
  template[rows] <- 0
  widths <- unname(widths[varies])
  counts <- unname(counts[varies])
  remaining <- as.double(nperm)
  function() {
    if (remaining == 0) {
      return(NULL)
    }
    size <- min(remaining, batch_size, .Machine$integer.max)
    result <- subset_columns(template, as.integer(rows), widths, counts, as.integer(size))
    remaining <<- remaining - size
    result
  }
}
