# Run beside the temporary native probe. Also run the earlier
# sparse-sampling/test-maps.R with this same conversion routine.
library(testthat)
source("probe.R")
plan <- function(n, k, method) {
  .Call("group_plan", as.integer(n), as.integer(k), method)
}

# Enumerate every way to break k ordered choices into consecutive groups.
# We can afford to try every break here because we stop at ten choices.
partitions <- function(k) {
  if (k == 0) { return(list(integer())) }
  result <- list()
  for (first in seq_len(k)) {
    for (rest in partitions(k - first)) {
      result[[length(result) + 1L]] <- c(first, rest)
    }
  }
  result
}

# Count calls to unif_rand() with R's Rejection setting. For a group,
# count how many inputs we can divide evenly among the ordered choices.
# A singleton uses R's direct index, including the extra 16-bit piece
# when the number of bits needed is exactly 16.
cost <- function(groups, n) {
  calls <- 0
  left <- as.double(n)
  for (size in groups) {
    if (size == 1) {
      bits <- ceiling(log2(left))
      calls <- calls + (1 + floor(bits / 16)) * 2^bits / left
    } else {
      ways <- prod(left + 1 - seq_len(size))
      if (ways > 2^30) { return(Inf) }
      calls <- calls + 2 * 2^30 / (2^30 - 2^30 %% ways)
    }
    left <- left - size
  }
  calls
}

test_that("we can save calls by leaving room for two pairs", {
  expect_identical(plan(820, 4, "greedy"), c(3L, 1L))
  expect_identical(plan(820, 4, "planned"), c(2L, 2L))
  expect_lt(cost(c(2, 2), 820), cost(rep(1, 4), 820))
  expect_lt(cost(rep(1, 4), 820), cost(c(3, 1), 820))
  # A pair fits here but two direct choices need fewer calls on average.
  expect_identical(plan(4096, 2, "planned"), c(1L, 1L))
})

test_that("the planned sequence minimizes expected calls over all legal breaks", {
  set.seed(403)
  before <- .Random.seed
  for (k in c(1, 2, 3, 4, 7, 10)) {
    candidates <- partitions(k)
    for (n in c(57, 100, 820, 1025, 1026, 4096, 10000, 32768, 32769,
                .Machine$integer.max)) {
      costs <- vapply(candidates, cost, numeric(1), n = n)
      # Enumeration starts with the shortest first group at each break,
      # so the last feasible partition always takes the largest first.
      greedy <- tail(candidates[is.finite(costs)], 1)[[1]]
      expect_identical(plan(n, k, "greedy"), greedy)
      groups <- plan(n, k, "planned")
      expect_true(is.integer(groups) && all(groups > 0) && sum(groups) == k)
      expect_equal(cost(groups, n), min(costs), tolerance = 1e-13)
    }
  }
  expect_identical(.Random.seed, before)
})

test_that("two accepted pairs give every set of four the same probability", {
  # Use six bits per pair so we can try all inputs. The first pair has
  # 8 * 7 choices. The second has 6 * 5 choices with two inputs each.
  first <- positions(0:63, 8:7, 6)
  second <- positions(0:63, 6:5, 6)
  expect_equal(sum(complete.cases(first)), 56)
  expect_equal(sum(complete.cases(second)), 60)
  # Represent each set of chosen units by the sum of distinct powers of two.
  counts <- integer(256)
  for (a in which(complete.cases(first))) {
    for (b in which(complete.cases(second))) {
      pool <- 2^(0:7)
      id <- 1
      for (j in 1 + c(first[a, ], second[b, ])) {
        id <- id + pool[j]
        pool[j] <- tail(pool, 1)
        pool <- head(pool, -1)
      }
      counts[id] <- counts[id] + 1L
    }
  }
  # Each set occurs in 4! orders, each with two input pairs.
  ids <- 1 + colSums(combn(2^(0:7), 4))
  expect_equal(counts[ids], rep(2 * factorial(4), choose(8, 4)))
  expect_equal(sum(counts[-ids]), 0)
})
