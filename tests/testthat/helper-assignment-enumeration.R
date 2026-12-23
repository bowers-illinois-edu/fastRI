# This test adapter names the proposed private constructor. No
# exported name, default work limit or choice of algorithm is needed.
enum_batches <- function(z, width, strata = NULL, clusters = NULL, ...) {
  .exact_assignment_batches(z, strata = strata, clusters = clusters,
                            batch_size = width, ...)
}

# For at most ten randomized units, start with every binary vector.
# The tests supply block membership by row number. Do not split on
# labels or ask fastRI which assignments are possible.
enum_reference <- function(z, blocks = list(seq_along(z))) {
  stopifnot(length(z) <= 10L)
  all <- t(as.matrix(expand.grid(rep(list(c(0, 1)), length(z)))))
  keep <- rep(TRUE, ncol(all))
  for (rows in blocks) {
    keep <- keep & colSums(all[rows, , drop = FALSE]) == sum(z[rows])
  }
  unname(all[, keep, drop = FALSE])
}

# Bound the number of calls by the known answer. An extra assignment
# or a generator that never stops should fail without an infinite loop.
enum_collect <- function(draw, total, width, rows) {
  starts <- seq.int(1, total, by = width)
  batches <- lapply(starts, function(first) {
    batch <- draw()
    expect_equal(dim(batch), c(rows, min(width, total - first + 1)))
    batch
  })
  expect_null(draw())
  expect_null(draw(1))
  do.call(cbind, batches)
}

# Sort whole columns only for the comparison of assignment frequencies.
# Comparing sets would miss repetitions. Keep the unsorted result to
# check that callers can find the same assignment on a second pass.
enum_sorted <- function(x) {
  key <- apply(x, 2, paste0, collapse = "")
  unname(x[, order(key), drop = FALSE])
}

enum_check <- function(z, reference, widths, ...) {
  first <- NULL
  for (width in widths) {
    before <- .GlobalEnv$.Random.seed
    draw <- enum_batches(z, width, ...)
    actual <- enum_collect(draw, ncol(reference), width, length(z))
    expect_identical(.GlobalEnv$.Random.seed, before)
    expect_identical(enum_sorted(actual), enum_sorted(reference))
    expect_equal(sum(colSums(actual != z) == 0), 1)
    if (is.null(first)) {
      first <- actual
    } else {
      expect_identical(actual, first)
    }
  }
  first
}
