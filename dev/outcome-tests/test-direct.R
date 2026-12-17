# Run with --reference-only before implementing direct_batches().
source("dev/outcome-tests/subsets.R")
reference_only <- "--reference-only" %in% commandArgs(trailingOnly = TRUE)
if (!reference_only) {
  source("dev/outcome-tests/direct.R")
}

check_scores <- function(z, block, y, possible = NULL) {
  # Use the same assignments for every comparison so that even one
  # changed tail decision is visible despite Monte Carlo variation.
  set.seed(901)
  Z <- subset_batches(z, block, 37L, 37L)()
  state <- .GlobalEnv$.Random.seed
  expected <- as.vector(crossprod(y, Z))
  observed <- drop(crossprod(y, z))
  selected <- apply(Z, 2, function(a) { sum(y[a == 1]) })
  stopifnot(isTRUE(all.equal(expected, selected, tolerance = 1e-12)))
  if (!is.null(possible)) {
    stopifnot(setequal(expected, possible), any(expected == observed),
              any(expected < observed), any(expected > observed))
  }
  if (reference_only) {
    return(invisible(NULL))
  }

  for (size in c(1L, 8L, 37L)) {
    set.seed(901)
    draw <- direct_batches(z, block, y, 37L, size)
    for (start in seq.int(1, 37, by = size)) {
      target <- expected[start:min(37, start + size - 1)]
      actual <- draw()
      stopifnot(is.numeric(actual), is.null(dim(actual)),
                isTRUE(all.equal(actual, target, tolerance = 1e-12)),
                identical(actual >= observed, target >= observed))
    }
    stopifnot(is.null(draw()), identical(.GlobalEnv$.Random.seed, state))
  }
}

# A fixed treated unit contributes 7. The fixed control contributes
# nothing. We select one of 1 and 3 plus one of 2, 2 and 4.
# The observed total 12 can arise from both 7+1+4 and 7+3+2.
check_scores(c(1, 0, 1, 0, 0, 0, 1), c(2, 1, 3, 2, 1, 4, 1),
             c(1, 2, 7, 3, 2, 99, 4), c(10, 12, 14))

# Two blocks of 50 exercise the benchmark decoder. Reverse factor
# levels so summing the first 50 outcomes as a block would be wrong.
block <- factor(rep(c("a", "b"), 50), levels = c("b", "a"))
z <- rep(c(1, 1, 0, 0), 25)
set.seed(63)
y <- rnorm(100)
check_scores(z, block, y)
if (!reference_only) {
  state <- .Random.seed
  empty <- direct_batches(z, block, y, 0L, 8L)
  stopifnot(is.null(empty()), identical(.Random.seed, state))
}
