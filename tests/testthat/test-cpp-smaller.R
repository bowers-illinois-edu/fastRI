# Proposed opt-in sampler. Keep the independent prototype tests in
# dev/smaller-group/ for the exhaustive two-control comparison.
test_that("each of 57 possible controls leaves exactly one treated set", {
  # At 57 units we first use the partial shuffle. One uniform index gives
  # each possible assignment probability 1/57. Check the actual columns,
  # including repeats, rather than estimating probabilities from frequencies.
  B <- 1000L
  set.seed(351)
  control <- sample.int(57L, B, replace = TRUE)
  after <- .GlobalEnv$.Random.seed
  expect_setequal(control, 1:57)
  expected <- outer(1:57, control, "!=") * 1

  set.seed(351)
  draw <- complete_randomization_batches(57, 56, B, sampler = "cpp_smaller")
  expect_identical(draw(), expected)
  expect_identical(.GlobalEnv$.Random.seed, after)

  set.seed(351)
  split_draw <- complete_randomization_batches(57, 56, B, 600, "integer",
                                                "cpp_smaller")
  first <- split_draw(400)
  last <- split_draw()
  expect_identical(cbind(first, last), matrix(as.integer(expected), 57, B))
  expect_null(split_draw())
  expect_identical(split_draw(0), matrix(integer(), 57, 0))
  expect_identical(.GlobalEnv$.Random.seed, after)

  # A single stratum must reproduce complete randomization. A treated
  # unit with score 1 contributes unless that unit was the control.
  z <- as.numeric(1:57 != 1)
  set.seed(351)
  one <- blocked_randomization_batches(z, rep(1, 57), B, sampler = "cpp_smaller")
  expect_identical(one(), expected)
  expect_identical(.GlobalEnv$.Random.seed, after)
  set.seed(351)
  sums <- sample_rank_sums(as.numeric(1:57 == 1), z, B, sampler = "cpp_smaller")
  expect_identical(sums[, 1], expected[1, ])
  expect_identical(.GlobalEnv$.Random.seed, after)
})

test_that("the smaller group changes only the partial shuffle outside pairs", {
  # At 56 units we number subsets. At 58 units with equal arms we
  # balance random labels. Preserve the seeded draws in both cases.
  for (design in list(c(56, 44), c(58, 29))) {
    n <- design[1]
    m <- design[2]
    set.seed(354)
    expected <- complete_randomization_batches(n, m, 31, sampler = "cpp")()
    after <- .GlobalEnv$.Random.seed
    set.seed(354)
    draw <- complete_randomization_batches(n, m, 31, sampler = "cpp_smaller")
    expect_identical(draw(), expected)
    expect_identical(.GlobalEnv$.Random.seed, after)
  }

  # At 57 units the smaller group can have up to 28 members. Switching
  # which arm has 28 members must reverse every label at the same seed.
  set.seed(355)
  selected <- replicate(31, { as.numeric(1:57 %in% sample.int(57, 28)) })
  after <- .GlobalEnv$.Random.seed
  for (m in c(28, 29)) {
    set.seed(355)
    draw <- complete_randomization_batches(57, m, 31, sampler = "cpp_smaller")
    expected <- if (m == 28) { selected } else { 1 - selected }
    expect_identical(draw(), expected)
    expect_identical(.GlobalEnv$.Random.seed, after)
  }
})

test_that("each assignment starts a fresh integer even for one pair", {
  # A single pair is also a completely randomized experiment. At pair
  # 31 we need a second integer because the first provides only 30 bits.
  for (pairs in c(1L, 31L)) {
    block <- rep(seq_len(pairs), each = 2)
    z <- rep(c(1, 0), pairs)
    set.seed(356)
    expected <- replicate(17, {
      words <- sample.int(2^30, ceiling(pairs / 30), replace = TRUE) - 1L
      bits <- matrix(as.integer(intToBits(words)), nrow = 32L)
      second <- as.vector(bits[1:30, , drop = FALSE])[seq_len(pairs)]
      as.numeric(rbind(1 - second, second))
    })
    after <- .GlobalEnv$.Random.seed
    if (pairs == 1L) {
      set.seed(356)
      draw <- complete_randomization_batches(2, 1, 17, sampler = "cpp_smaller")
      expect_identical(draw(), expected)
      expect_identical(.GlobalEnv$.Random.seed, after)
    }
    set.seed(356)
    draw <- blocked_randomization_batches(z, block, 17, sampler = "cpp_smaller")
    expect_identical(draw(), expected)
    expect_identical(.GlobalEnv$.Random.seed, after)
    set.seed(356)
    sums <- sample_rank_sums(diag(length(z)), z, 17, block, "cpp_smaller")
    expect_identical(unname(sums), t(expected))
    expect_identical(.GlobalEnv$.Random.seed, after)
  }
})

test_that("two strata with 90 treated each draw their own controls", {
  # Reusing the same ten controls would preserve both treated counts
  # but force the difference between the two rank sums to zero.
  block <- rep(1:2, 100)
  z <- as.numeric(1:200 <= 180)
  score <- as.vector(rbind(1:100, -(1:100)))
  set.seed(357)
  expected <- replicate(37, {
    a <- sample.int(100, 10)
    b <- sample.int(100, 10)
    as.numeric(rbind(!(1:100 %in% a), !(1:100 %in% b)))
  })
  after <- .GlobalEnv$.Random.seed
  difference <- crossprod(expected, score)
  expect_true(any(difference != 0))
  set.seed(357)
  draw <- blocked_randomization_batches(z, block, 37, sampler = "cpp_smaller")
  expect_identical(draw(), expected)
  expect_identical(.GlobalEnv$.Random.seed, after)
  set.seed(357)
  sums <- sample_rank_sums(score, z, 37, block, "cpp_smaller")
  expect_identical(sums, difference)
  expect_identical(.GlobalEnv$.Random.seed, after)
})

test_that("mixed strata use independent draws for labels and shared draws for scores", {
  # First treat one member of each pair using two bits of a fresh word.
  # In the larger strata draw 10 treated and 10 controls independently.
  # The last two strata are fixed. Interleave rows to detect misalignment.
  widths <- c(100L, 2L, 100L, 2L, 2L, 1L)
  counts <- c(10L, 1L, 90L, 1L, 0L, 1L)
  position <- sequence(widths)
  block <- rep(seq_along(widths), widths)
  rows <- order(position)
  z <- as.integer(position <= counts[block])[rows]
  block <- block[rows]
  B <- 41L
  expected <- matrix(0L, length(z), B)
  set.seed(352)
  for (j in seq_len(B)) {
    word <- sample.int(2^30, 1L, replace = TRUE) - 1L
    bits <- as.integer(intToBits(word))[1:2]
    expected[block == 2, j] <- c(1L - bits[1], bits[1])
    expected[block == 4, j] <- c(1L - bits[2], bits[2])
    treated <- sample.int(100, 10)
    controls <- sample.int(100, 10)
    expected[block == 1, j] <- as.integer(1:100 %in% treated)
    expected[block == 3, j] <- as.integer(!(1:100 %in% controls))
    expected[block == 6, j] <- 1L
    if (j == 7L) {
      after_seven <- .GlobalEnv$.Random.seed
    }
  }
  after <- .GlobalEnv$.Random.seed
  expect_true(all(rowsum(expected, block) == counts))

  set.seed(352)
  draw <- blocked_randomization_batches(z, block, B, 20, "integer", "cpp_smaller")
  first <- draw(7)
  expect_identical(draw(0), matrix(integer(), length(z), 0L))
  expect_identical(.GlobalEnv$.Random.seed, after_seven)
  middle <- draw()
  last <- draw()
  expect_identical(c(ncol(first), ncol(middle), ncol(last)), c(7L, 20L, 14L))
  expect_identical(cbind(first, middle, last), expected)
  expect_null(draw())
  expect_identical(.GlobalEnv$.Random.seed, after)

  # A score column for each unit lets us recover its treatment from the
  # sum. Different assignments can otherwise have the same rank sum.
  storage.mode(expected) <- "double"
  set.seed(352)
  whole <- blocked_randomization_batches(z, block, B, sampler = "cpp_smaller")
  expect_identical(whole(), expected)
  expect_identical(.GlobalEnv$.Random.seed, after)
  set.seed(352)
  labels <- sample_rank_sums(diag(length(z)), z, B, block, "cpp_smaller")
  expect_identical(unname(labels), t(expected))
  expect_identical(.GlobalEnv$.Random.seed, after)

  id <- seq_along(z)
  scores <- cbind(signed = id - 100, squared = id^2)
  set.seed(352)
  a <- sample_rank_sums(scores, z, 7, block, "cpp_smaller")
  expect_identical(.GlobalEnv$.Random.seed, after_seven)
  b <- sample_rank_sums(scores, z, B - 7, block, "cpp_smaller")
  expect_identical(rbind(a, b), crossprod(expected, scores))
  expect_identical(.GlobalEnv$.Random.seed, after)
})

test_that("a rounded total cannot change either inclusive tail", {
  # All 90 treated scores sum to at most 2^53 - 1. The grand total
  # is 2^53 + 9. Rounding that total before subtracting ten controls
  # can lose every tie at the observed maximum.
  z <- as.numeric(1:100 <= 90)
  score <- c(2^53 - 90, rep(1, 99))
  observed <- 2^53 - 1
  B <- 1000L
  set.seed(345)
  tied <- replicate(B, { !(1L %in% sample.int(100, 10)) })
  after <- .GlobalEnv$.Random.seed
  expect_true(any(tied) && any(!tied))
  expected <- ifelse(tied, observed, 90)
  # Only draws treating unit 1 tie the observation. The caller adds
  # the observation once and keeps every sampled tie.
  p <- (1 + sum(tied)) / (B + 1)
  set.seed(345)
  sums <- sample_rank_sums(cbind(up = score, down = -score), z, B,
                           sampler = "cpp_smaller")
  expect_identical(.GlobalEnv$.Random.seed, after)
  expect_identical(sums, cbind(up = expected, down = -expected))
  expect_equal((1 + sum(sums[, "up"] >= observed)) / (B + 1), p, tolerance = 0)
  expect_equal((1 + sum(sums[, "down"] <= -observed)) / (B + 1), p, tolerance = 0)

  # The limit applies to 90 treated scores even though we sample only
  # ten controls. Raising the largest score by one reaches 2^53.
  score[1] <- score[1] + 1
  expect_error(sample_rank_sums(score, z, 1, sampler = "cpp_smaller"),
               "absolute scores")
  expect_identical(.GlobalEnv$.Random.seed, after)
})

test_that("existing callers still select 90 treated units at the old seed", {
  # The private patch changed the draws for this allocation. Existing
  # calls must keep the old draws even after the new option is available.
  z <- as.numeric(1:100 <= 90)
  block <- rep(1, 100)
  B <- 17L
  set.seed(353)
  expected <- replicate(B, { as.numeric(1:100 %in% sample.int(100, 90)) })
  after <- .GlobalEnv$.Random.seed
  set.seed(353)
  expect_identical(complete_randomization_batches(100, 90, B)(), expected)
  expect_identical(.GlobalEnv$.Random.seed, after)
  set.seed(353)
  expect_identical(complete_randomization_batches(100, 90, B, sampler = "cpp")(),
                   expected)
  expect_identical(.GlobalEnv$.Random.seed, after)
  set.seed(353)
  expect_identical(blocked_randomization_batches(z, block, B)(), expected)
  expect_identical(.GlobalEnv$.Random.seed, after)
  set.seed(353)
  expect_identical(sample_rank_sums(1:100, z, B), crossprod(expected, 1:100))
  expect_identical(.GlobalEnv$.Random.seed, after)
  for (sampler in c("cpp", "cpp_pairs")) {
    set.seed(353)
    draw <- blocked_randomization_batches(z, block, B, sampler = sampler)
    expect_identical(draw(), expected)
    expect_identical(.GlobalEnv$.Random.seed, after)
    set.seed(353)
    sums <- sample_rank_sums(1:100, z, B, block, sampler)
    expect_identical(sums, crossprod(expected, 1:100))
    expect_identical(.GlobalEnv$.Random.seed, after)
  }
})


test_that("fixed and empty designs leave the next random draw unchanged", {
  set.seed(358)
  before <- .GlobalEnv$.Random.seed
  for (m in c(0, 100)) {
    draw <- complete_randomization_batches(100, m, 3, sampler = "cpp_smaller")
    expect_identical(draw(), matrix(m / 100, 100, 3))
  }
  empty <- complete_randomization_batches(100, 90, 0, sampler = "cpp_smaller")
  expect_null(empty())
  z <- as.numeric(1:100 <= 90)
  expect_identical(sample_rank_sums(1:100, z, 0, sampler = "cpp_smaller"),
                   matrix(numeric(), 0, 1))
  expect_identical(.GlobalEnv$.Random.seed, before)
})

test_that("changing the sampling method cannot silently bias the draws", {
  # Check the method at draw time. A failed request must remain available.
  old <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  kind <- RNGkind()[3]
  on.exit({
    suppressWarnings(RNGkind(sample.kind = kind))
    if (is.null(old)) {
      rm(".Random.seed", envir = .GlobalEnv)
    } else {
      assign(".Random.seed", old, envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(359)
  draw <- complete_randomization_batches(100, 90, 1, sampler = "cpp_smaller")
  suppressWarnings(RNGkind(sample.kind = "Rounding"))
  before <- .GlobalEnv$.Random.seed
  expect_error(draw(), "Rejection")
  z <- as.numeric(1:100 <= 90)
  expect_error(sample_rank_sums(1:100, z, 1, sampler = "cpp_smaller"), "Rejection")
  expect_identical(.GlobalEnv$.Random.seed, before)
  RNGkind(sample.kind = "Rejection")
  expect_identical(dim(draw()), c(100L, 1L))
  expect_null(draw())
})
