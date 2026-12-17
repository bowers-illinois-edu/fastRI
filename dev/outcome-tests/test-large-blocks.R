# The subset decoder numbers the possible assignments for small blocks.
# Large blocks must work even when R cannot represent their count.
# Run from the project root with --reference-only to check the proposed
# large-block draws against the earlier C++ implementation.
source("dev/outcome-tests/direct.R")
source("dev/block-benchmark/compiled.R")
reference_only <- "--reference-only" %in% commandArgs(trailingOnly = TRUE)

# Count the ways to treat 28 of 56 by allocating treatment between
# two halves. Direct choose(56, 28) can be off by one on this machine.
ways <- sum(choose(28, 0:28)^2)
stopifnot(ways == 7648690600760440)
last <- decode_subsets(56, 28, ways - 1)
stopifnot(sum(last) == 28,
          inherits(try(decode_subsets(56, 28, ways), silent = TRUE), "try-error"))

check_draws <- function(z, block, expected, state) {
  # Compare every assignment and every sum with the reference. Checking
  # only treated counts would miss reuse of the same draw across blocks.
  B <- ncol(expected)
  y <- as.double(seq_along(z))
  target <- as.vector(crossprod(y, expected))
  observed <- sum(y[z == 1])
  for (size in c(1L, 3L, B)) {
    set.seed(701)
    before <- .Random.seed
    draw <- subset_batches(z, block, B, size)
    stopifnot(identical(.Random.seed, before))
    for (i in seq.int(1, B, by = size)) {
      cols <- i:min(i + size - 1, B)
      stopifnot(identical(draw(), expected[, cols, drop = FALSE]))
    }
    stopifnot(is.null(draw()), identical(.Random.seed, state))

    set.seed(701)
    scores <- direct_batches(z, block, y, B, size)
    stopifnot(identical(.Random.seed, before), attr(scores, "observed") == observed)
    for (i in seq.int(1, B, by = size)) {
      cols <- i:min(i + size - 1, B)
      actual <- scores()
      stopifnot(identical(actual, target[cols]),
                identical(actual >= observed, target[cols] >= observed))
    }
    stopifnot(is.null(scores()), identical(.Random.seed, state))
  }
}

# Complete randomization is one block. Treating 50,000 of 100,000
# must not require calculating or listing all possible assignments.
check_complete <- function(n, m) {
  # Center the observed treated rows so that either tail is possible.
  z <- as.numeric(seq_len(n) %in% (floor((n - m)/2) + seq_len(m)))
  block <- rep(1L, n)
  set.seed(701)
  expected <- replicate(7, {
    column <- numeric(n)
    if (m == n) {
      column[] <- 1
    } else if (m > 0) {
      column[sample.int(n, m)] <- 1
    }
    column
  })
  state <- .Random.seed
  if (n == 1000L) {
    scores <- drop(crossprod(seq_len(n), expected))
    observed <- sum(which(z == 1))
    stopifnot(any(scores < observed), any(scores > observed))
  }
  set.seed(701)
  earlier <- compiled_blocked_batches(z, block, 7L, 7L)
  stopifnot(identical(earlier(), expected), identical(state, .Random.seed))
  if (!reference_only) {
    check_draws(z, block, expected, state)
  }
}

# The first block uses one subset number. The second uses sampling
# without replacement. The third consumes no random numbers. The
# last has one control. Factor levels and row order deliberately differ.
check_mixed <- function() {
  block <- factor(rep(c("B", "A", "D", "C"), 57), levels = LETTERS[1:4])
  block <- block[-max(which(block == "A"))] # Leave 56 units in A.
  rows <- split(seq_along(block), block)
  stopifnot(all(lengths(rows) == c(56, 57, 57, 57)))
  z <- numeric(length(block))
  z[c(rows$A[1:2], rows$B[1:23], rows$C, rows$D[1:56])] <- 1
  set.seed(701)
  expected <- replicate(7, {
    column <- numeric(length(z))
    # With two treated we can draw the reference rank using sample.int().
    # R rejects a population size as large as the count for 28 treated.
    rank <- sample.int(choose(56, 2), 1, replace = TRUE) - 1
    column[rows$A] <- decode_subsets(56, 2, rank)
    column[rows$B[sample.int(57, 23)]] <- 1
    column[rows$C] <- 1
    column[rows$D[sample.int(57, 56)]] <- 1
    column
  })
  state <- .Random.seed
  stopifnot(all(rowsum(expected, block) == c(2, 23, 57, 56)))
  if (!reference_only) {
    check_draws(z, block, expected, state)
  }
}

for (m in c(28L, 0L, 1L, 56L, 57L)) {
  check_complete(57L, m)
}
check_complete(1000L, 500L)
check_complete(100000L, 50000L)
check_mixed()

# With identical block sizes, copying the first selection to both blocks
# would keep both treated counts correct but change the null distribution.
n <- 100000L
block <- rep(1:2, n)
z <- rep(c(1, 1, 0, 0), n/2)
set.seed(701)
expected <- replicate(7, {
  column <- numeric(2 * n)
  column[2 * sample.int(n, n/2) - 1] <- 1
  column[2 * sample.int(n, n/2)] <- 1
  column
})
state <- .Random.seed
if (!reference_only) {
  check_draws(z, block, expected, state)
}

# Leaving any of the 54 zeros untreated gives exactly the observed
# outcomes. Adding them in random selection order can lose a tie.
B <- 1000L
y <- c(0.1, 0.2, 0.3, rep(0, 54))
z <- c(rep(1, 56), 0)
set.seed(701)
ties <- replicate(B, { all(1:3 %in% sample.int(57, 56)) })
stopifnot(any(ties), any(!ties))
if (!reference_only) {
  source("dev/outcome-tests/run-test.R")
  set.seed(701)
  result <- run_test("direct", z, rep(1, 57), y, B)
  stopifnot(all(result$scores[ties] == ((0.1 + 0.2) + 0.3)),
            identical(result$tail, ties), result$p == (1 + sum(ties))/(1 + B))
}
