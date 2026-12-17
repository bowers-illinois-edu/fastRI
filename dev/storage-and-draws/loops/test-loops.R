# First run all the independent reference checks in test-corrections.R
# against the new build. It supplies one_assignment and reference_row.
source("reference-tests.R")

# If the initial marks already give the requested count, neither loop
# may advance R's state. For the same initial marks also force one
# addition and one removal. Keep all three targets in the same start.
initial_marks <- function(n, start) {
  groups <- ceiling(n / 30)
  size <- if (start == "half") { groups } else { 3 * groups }
  words <- sample.int(2^30, size, replace = TRUE) - 1L
  b <- matrix(as.integer(intToBits(words)), 32)[1:30, , drop = FALSE]
  if (start == "half") {
    return(b[seq_len(n)])
  }
  i <- seq(1, size, by = 3)
  triples <- b[, i] + 2 * b[, i + 1] + 4 * b[, i + 2]
  as.integer(triples[seq_len(n)] %in% c(3, 5, 7))
}

test_that("both loops add, remove or keep marks without changing the draw sequence", {
  # At 61 the switch uses 15 bits. At 64 it uses R directly.
  for (n in c(61, 64)) {
    for (start in c("half", "eighths")) {
      for (seed in 1:1000) {
        set.seed(seed)
        marks <- initial_marks(n, start)
        targets <- sum(marks) + (-1:1)
        fraction <- pmin(targets, n - targets) / n
        if (start == "half" && all(fraction > 0.43)) {
          break
        }
        if (start == "eighths" && all(targets / n >= 0.32 & targets / n <= 0.43)) {
          break
        }
      }
      expect_lt(seed, 1000)
      for (k in targets) {
        set.seed(seed)
        expected <- if (k == sum(marks)) {
          initial_marks(n, start)
        } else {
          one_assignment(n, k, start)
        }
        state <- .Random.seed
        set.seed(seed)
        draw <- complete_randomization_batches(n, k, 1, 1, "integer", "cpp_rule")
        expect_identical(as.vector(draw()), expected)
        expect_identical(.Random.seed, state)
      }
    }
  }
})
