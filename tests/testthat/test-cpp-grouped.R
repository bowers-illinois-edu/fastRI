# Independent reference for grouped positions. See docs/grouped-draws.md.
# Decode one ordered choice by division. The C++ sampler instead
# multiplies the successive remainders. A retry keeps earlier groups.
grouped_reference <- function(n, groups, B) {
  rejected <- integer(length(groups))
  result <- matrix(0L, n, B)
  for (draw in seq_len(B)) {
    pool <- seq_len(n)
    left <- n
    for (g in seq_along(groups)) {
      widths <- left + 1 - seq_len(groups[g])
      if (length(widths) == 1) {
        index <- sample.int(left, 1) - 1
      } else {
        ways <- prod(widths)
        repeat {
          x <- sample.int(2^30, 1, replace = TRUE) - 1
          # Keep every intermediate product below 2^53.
          high <- floor(x / 32768) * ways
          low <- (high %% 32768) * 32768 + (x %% 32768) * ways
          if (low %% 2^30 >= 2^30 %% ways) { break }
          rejected[g] <- rejected[g] + 1L
        }
        index <- floor(high / 32768) + floor(low / 2^30)
      }
      for (i in seq_along(widths)) {
        remaining <- prod(widths[-seq_len(i)])
        j <- 1 + floor(index / remaining) %% widths[i]
        result[pool[j], draw] <- 1L
        pool[j] <- pool[left]
        left <- left - 1
      }
    }
  }
  list(z = result, rejected = rejected)
}

test_that("cpp_grouped uses the planned positions in both arms and retries whole groups", {
  # Two pairs at 820 avoid frequent retries with triples. At 4096
  # taking two single draws is cheaper. At 32769 the first choice
  # cannot join a group. The last two fit but singles cost less.
  for (design in list(c(57, 2), c(100, 4, 3, 3), c(820, 2, 2),
                      c(4096, 1, 1), c(10000, 2, 2), c(32769, 1, 1, 1))) {
    n <- design[1]
    groups <- design[-1]
    B <- if (n == 10000) { 201L } else { 17L }
    set.seed(106)
    ref <- grouped_reference(n, groups, B)
    after <- .GlobalEnv$.Random.seed
    if (n == 10000) { expect_true(all(ref$rejected > 0)) }
    for (m in c(sum(groups), n - sum(groups))) {
      expected <- if (m == sum(groups)) { ref$z } else { 1L - ref$z }
      set.seed(106)
      draw <- complete_randomization_batches(n, m, B, B, "integer", "cpp_grouped")
      expect_identical(cbind(draw(3), draw()), expected)
      expect_null(draw())
      expect_identical(.GlobalEnv$.Random.seed, after)
      scores <- cbind(rank = seq_len(n), tied = seq_len(n) %% 3)
      set.seed(106)
      sums <- sample_rank_sums(scores, seq_len(n) <= m, B, sampler = "cpp_grouped")
      expect_identical(sums, crossprod(expected, scores))
      expect_identical(.GlobalEnv$.Random.seed, after)
    }
  }
})

test_that("cpp_grouped preserves assignments through changes of stratum and batch", {
  sizes <- c(2, 4000, 4000, 10000, 820, 2048, 58, 56, 3, 4)
  treated <- c(1, 100, 101, 2, 816, 5, 29, 11, 3, 0)
  block <- rep(seq_along(sizes), sizes)[order(sequence(sizes))]
  rows <- split(seq_along(block), block)
  z <- as.integer(ave(seq_along(block), block, FUN = seq_along) <= treated[block])
  set.seed(109)
  expected <- replicate(23, {
    one <- numeric(length(z))
    for (b in seq_along(rows)) {
      one[rows[[b]]] <- complete_randomization_batches(
        sizes[b], treated[b], 1, sampler = "cpp_grouped")()
    }
    one
  })
  after <- .GlobalEnv$.Random.seed
  set.seed(109)
  draw <- blocked_randomization_batches(z, block, 23, 10, sampler = "cpp_grouped")
  expect_identical(cbind(draw(3), draw(), draw()), expected)
  expect_true(all(rowsum(expected, block) == treated))
  expect_identical(.GlobalEnv$.Random.seed, after)
  set.seed(109)
  score <- cbind(unit = seq_along(z), ties = seq_along(z) %% 3)
  first <- sample_rank_sums(score, z, 6, block, "cpp_grouped")
  rest <- sample_rank_sums(score, z, 17, block, "cpp_grouped")
  expect_identical(rbind(first, rest), crossprod(expected, score))
  expect_identical(.GlobalEnv$.Random.seed, after)
})

test_that("grouping leaves fixed, small, balanced and ungroupable designs unchanged", {
  for (d in list(c(2, 1), c(56, 4), c(58, 29), c(100, 0), c(100, 100),
                 c(820, 1), c(32769, 2), c(70000, 5))) {
    set.seed(960)
    ref <- complete_randomization_batches(d[1], d[2], 11, sampler = "cpp_smaller")()
    after <- .GlobalEnv$.Random.seed
    set.seed(960)
    expect_identical(complete_randomization_batches(
      d[1], d[2], 11, sampler = "cpp_grouped")(), ref)
    expect_identical(.GlobalEnv$.Random.seed, after)
  }
})

test_that("a control minority does not change a treated tie by subtraction", {
  score <- c(2^53 - 90, rep(1, 99))
  set.seed(108)
  z <- complete_randomization_batches(100, 90, 101, sampler = "cpp_grouped")()
  set.seed(108)
  sums <- sample_rank_sums(score, 1:100 <= 90, 101, sampler = "cpp_grouped")
  expect_equal(sums[, 1], ifelse(z[1, ] == 1, 2^53 - 1, 90), tolerance = 0)
})
test_that("a large stratum can admit pairs after a long run of single choices", {
  # At 23171 units a pair has more than 2^29 possibilities. At 23170
  # we can give each pair two inputs, so grouping now saves calls.
  n <- 32769L
  set.seed(961)
  z <- grouped_reference(n, c(rep(1, 9599), 2), 1)$z
  after <- .GlobalEnv$.Random.seed
  set.seed(961)
  expect_identical(complete_randomization_batches(
    n, 9601, 1, storage = "integer", sampler = "cpp_grouped")(), z)
  expect_identical(.GlobalEnv$.Random.seed, after)
  set.seed(961)
  sums <- sample_rank_sums(seq_len(n), seq_len(n) <= 9601, 1, sampler = "cpp_grouped")
  expect_identical(sums, crossprod(z, seq_len(n)))
  expect_identical(.GlobalEnv$.Random.seed, after)
})
