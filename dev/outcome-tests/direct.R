source("dev/outcome-tests/subsets.R", local = TRUE)

# A draw returns the treated sum for each assignment in the batch.
# Compare these sums with attr(draw, "observed") to preserve block order.
direct_batches <- function(z, block, y, nperm, batch_size = max(1, floor(1e6 / length(z))),
                           sampler = "default") {
  stopifnot(is.numeric(y), is.null(dim(y)), length(y) == length(z), all(is.finite(y)))
  rank_batches(z, block, nperm, batch_size, y, sampler)
}
