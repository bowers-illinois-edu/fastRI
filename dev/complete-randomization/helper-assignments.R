# An independent reference for the order of columns in the four-unit tests.
pairs <- utils::combn(4, 2, function(pair) { as.numeric(1:4 %in% pair) })
wilcoxon <- list(name = "Wilcoxon", scale = FALSE)
stephenson <- list(name = "Stephenson", s = 3, scale = FALSE)

# Ask for a known number of batches so a broken stopping rule cannot hang
# the tests. Retain the tiny batches here to inspect what each package sees.
replay <- function(assignments, size) {
  next_batch <- fastRI:::assignment_batches(assignments, batch_size = size)
  batches <- lapply(seq_len(ceiling(ncol(assignments) / size)), function(i) {
    next_batch()
  })
  expect_null(next_batch())
  expect_identical(do.call(cbind, batches), assignments)
  batches
}

# Whole numbers can occupy several columns. Comparing the values through
# RIQITE avoids losing the differences we want these tests to detect.
expect_same_sums <- function(actual, expected) {
  expect_true(RIQITE::is_whole(actual))
  expect_equal(nrow(actual), nrow(expected))
  expect_true(all(RIQITE::whole_compare(actual, expected) == 0))
}
