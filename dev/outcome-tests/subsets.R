# Compile only the development prototype. No package dependency changes.
source("R/assignment-batches.R", local = TRUE)
source("dev/outcome-tests/whole-units.R", local = TRUE)
Rcpp::sourceCpp("dev/outcome-tests/decode.cpp", env = environment())

decode_subsets <- function(n, k, ranks) {
  stopifnot(is_count(n), is_count(k), n >= 1, n <= 56, k <= n, is.numeric(ranks))
  decode_ranks(n, k, ranks)
}

subset_batches <- function(z, block, nperm, batch_size = max(1, floor(1e6 / length(z))),
                           sampler = "default") {
  rank_batches(z, block, nperm, batch_size, NULL, sampler)
}

# Both consumers must visit blocks in the same order for a given seed.
rank_batches <- function(z, block, nperm, batch_size, y, sampler = "default") {
  stopifnot(length(z) > 0, length(z) <= .Machine$integer.max,
            is.null(dim(z)), is.numeric(z) || is.logical(z),
            all(z %in% 0:1), length(z) == length(block), is.atomic(block),
            is.null(dim(block)), !anyNA(block), is_count(nperm))
  check_batch_size(batch_size)
  stopifnot(is.character(sampler), length(sampler) == 1L,
            sampler %in% c("default", "fair_bits"))
  fair_bits <- sampler == "fair_bits"
  blocks <- split(seq_along(z), block, drop = TRUE)
  widths <- lengths(blocks, use.names = FALSE)
  counts <- vapply(blocks, function(idx) { as.integer(sum(z[idx])) }, 0L)
  rows <- unlist(blocks, use.names = FALSE)
  if (!is.null(y)) {
    # Copy outcomes into block order once for sequential access.
    y <- as.double(y[rows])
  }
  left <- as.double(nperm)
  draw <- function() {
    if (left == 0) {
      return(NULL)
    }
    if (RNGkind()[3] != "Rejection") {
      stop("Use R's rejection sampler for uniform subset ranks.")
    }
    size <- min(batch_size, left, .Machine$integer.max)
    if (is.null(y)) {
      result <- rank_columns(rows, widths, counts, size, fair_bits)
    } else {
      result <- rank_sums(y, widths, counts, size, fair_bits)
    }
    left <<- left - size
    result
  }
  if (!is.null(y)) {
    # Score the observed assignment once without consuming a random draw.
    attr(draw, "observed") <- observed_sum(y, as.integer(z[rows]), widths)
  }
  draw
}
