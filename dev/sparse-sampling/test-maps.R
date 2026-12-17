# Run in dev/sparse-sampling. probe.R must call the same C++ routines
# as the private samplers. Inputs and positions start at zero. Unit IDs
# start at one, as in R. Each row of the answer is one trial.
library(testthat)
source("probe.R")

test_that("numbering all pairs in the first large stratum skips none", {
  # Order first by the larger member, then by the smaller member.
  pairs <- t(combn(57L, 2L))
  expected <- pairs[order(pairs[, 2], pairs[, 1]), ]
  expect_equal(decode(57, 2, 0:1595), expected, tolerance = 0)
})

test_that("the count fits exactly or we leave selection to cpp_smaller", {
  # For two of 2^27, the count is 2^53 - 2^26.
  # One more unit takes us to 2^53 + 2^26. Never allocate those rows.
  expect_equal(ways(2^27, 2), 2^53 - 2^26, tolerance = 0)
  expect_true(is.na(ways(2^27 + 1, 2)))
  expect_equal(ways(100, 13), 7110542499799200, tolerance = 0)
  expect_true(is.na(ways(100, 14)))
  expect_true(is.na(ways(10000, 10)))
  # Multiplying first in a 64-bit integer can overflow even when
  # the final answer would simply mean we cannot number these sets.
  expect_true(is.na(ways(.Machine$integer.max, 3)))
})

# Count subsets of each size by including or omitting the last unit.
# Only columns through size 13 are needed, so every entry is exact.
pascal <- matrix(0, 101L, 14L)
pascal[, 1] <- 1
for (n in 1:100) {
  pascal[n + 1, 2:14] <- pascal[n, 1:13] + pascal[n, 2:14]
}

test_that("adjacent subset numbers above 2^52 still identify different sets", {
  # Count the sets preceding each decoded set, working back from its
  # largest unit. If that unit is u, all sets drawn from 1,...,u-1
  # come first. Then count earlier sets that also contain u.
  count <- pascal[101, 14]
  ranks <- c(0, 1, pascal[100, 14] + (-1:1), 2^52 + (-1:1), count - 2:1)
  rows <- decode(100, 13, ranks)
  expect_equal(dim(rows), c(length(ranks), 13))
  expect_true(all(rows %in% 1:100))
  recovered <- apply(rows, 1, function(ids) {
    stopifnot(all(diff(ids) > 0))
    sum(pascal[cbind(ids, 2:14)])
  })
  expect_equal(recovered, ranks, tolerance = 0)
})

test_that("each accepted ordered draw has the same number of inputs", {
  # Algorithm 2 in Brackett-Rozinsky and Lemire, with eight random
  # bits so we can count every outcome. Reject a whole row at once.
  for (widths in list(5:4, 5:3)) {
    out <- positions(0:255, widths, bits = 8)
    expect_equal(dim(out), c(256L, length(widths)))
    rejected <- is.na(out[, 1])
    expect_equal(rejected, (0:255 * prod(widths)) %% 256 < 16)
    expect_true(all(is.na(out[rejected, ])))
    ok <- out[!rejected, ]
    # There are 20 pairs or 60 triples. Check the joint law because
    # correct probabilities for each position alone do not suffice.
    index <- ok[, 1]
    for (j in 2:length(widths)) {
      index <- index * widths[j] + ok[, j]
    }
    expect_true(all(ok >= 0 & ok < rep(widths, each = nrow(ok))))
    expect_equal(index, floor((0:255)[!rejected] * prod(widths) / 256))
    expect_equal(tabulate(index + 1, prod(widths)), rep(240 / prod(widths), prod(widths)))
  }
})

test_that("the 30-bit conversion handles rejection right at the cutoff", {
  # 1025 * 1024 * 1023 = 2^30 - 1024. The final remainder for
  # x = 2^20 - 1 is exactly 1024. For x = 2^20 it is zero.
  x <- c(0, 1, 2^20 - 1, 2^20, 2^30 - 1)
  out <- positions(x, 1025:1023, bits = 30)
  expect_true(all(is.na(out[c(1, 4), ])))
  expect_false(anyNA(out[c(2, 3, 5), ]))
  expect_equal(out[2, ], c(0, 0, 0))
  expect_equal(out[5, ], c(1024, 1023, 1022))
})
