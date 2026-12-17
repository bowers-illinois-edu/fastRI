# Run from the fastperm root with the sibling RItools checkout.
# --reference-only exercises these tests before a prototype is available.
# The default run must also test the prototype. Never silently fall back to R.
source("dev/block-benchmark/test-full.R")
source("dev/block-benchmark/full.R")

check_sampler <- function(make_batches) {
  # Matching block margins alone would miss assigning the same 25 positions
  # to every block. Compare the complete assignments to RItools instead.
  # Factor order differs from row order, and rows are interleaved.
  block <- factor(rep(c("b", "a", "c"), 50), levels = c("c", "b", "a"))
  z <- rep(c(1, 0), 75)
  rows <- split(seq_along(z), block)
  counts <- as.integer(tapply(z, block, sum))
  stopifnot(all(counts == 25L))
  for (seed in c(901, 902)) {
    set.seed(seed)
    expected <- replicate(37, {
      ri$draw_within_stratum_z(rows, counts, length(z))
    })
    state <- .GlobalEnv$.Random.seed
    following <- runif(5)

    # The last batch of eight requested columns contains only five.
    # A sampler that rounds up would consume extra random numbers.
    for (size in c(1L, 8L, 37L)) {
      set.seed(seed)
      before <- .GlobalEnv$.Random.seed
      draw <- make_batches(z, block, 37L, size)
      stopifnot(identical(before, .GlobalEnv$.Random.seed))
      for (start in seq.int(1L, 37L, by = size)) {
        last <- min(start + size - 1L, 37L)
        actual <- draw()
        stopifnot(identical(actual, expected[, start:last, drop = FALSE]))
        for (idx in rows) {
          stopifnot(all(colSums(actual[idx, , drop = FALSE]) == 25))
        }
      }
      stopifnot(is.null(draw()), is.null(draw()),
                identical(state, .GlobalEnv$.Random.seed),
                identical(following, runif(5)))
    }
  }

  # A package can stop early. Only the requested batch may advance R's
  # stream, even if the caller asks for 10,000 draws at construction.
  set.seed(903)
  first <- replicate(3, { ri$draw_within_stratum_z(rows, counts, length(z)) })
  state <- .GlobalEnv$.Random.seed
  set.seed(903)
  draw <- make_batches(z, block, 10000L, 3L)
  stopifnot(identical(draw(), first), identical(.GlobalEnv$.Random.seed, state))
  empty <- make_batches(z, block, 0L, 3L)
  stopifnot(is.null(empty()), identical(.GlobalEnv$.Random.seed, state))

  # The observed block counts, not half the block size, determine the
  # design. Fixed blocks consume no random numbers in fastperm.
  block <- factor(c("A", "F", "B", "B", "A", "B", "G", "A"),
                  levels = c("F", "B", "G", "A"))
  z <- c(1, 1, 1, 0, 0, 1, 0, 0)
  set.seed(904)
  expected <- replicate(17, {
    from_B <- c(3, 4, 6)[sample.int(3, 2)]
    from_A <- c(1, 5, 8)[sample.int(3, 1)]
    as.numeric(1:8 %in% c(2, from_B, from_A))
  })
  state <- .GlobalEnv$.Random.seed
  set.seed(904)
  draw <- make_batches(z, block, 17L, 8L)
  stopifnot(identical(cbind(draw(), draw(), draw()), expected),
            is.null(draw()), identical(.GlobalEnv$.Random.seed, state))

  # Substitute only the sampler in the existing balance-test benchmark.
  # The checks include ties, p = 0.05 and all five-covariate scores.
  run <- batched_sigma_x_test
  scope <- new.env(parent = environment(run))
  scope$blocked_randomization_batches <- make_batches
  environment(run) <- scope
  check_full_test(run(ri, batch_size = 8L))
}

check_sampler(blocked_randomization_batches)
cat("R sampler agrees with the assignment and balance-test references.\n")
if (!("--reference-only" %in% commandArgs(trailingOnly = TRUE))) {
  prototype <- new.env()
  sys.source("dev/block-benchmark/compiled.R", envir = prototype)
  check_sampler(prototype$compiled_blocked_batches)
  cat("Compiled sampler agrees with the assignment and balance-test references.\n")
}
