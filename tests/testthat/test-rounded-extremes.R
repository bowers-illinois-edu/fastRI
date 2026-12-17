# The second stratum always contributes 2^60. That changes no
# one-sided test, but R stores all three possible totals identically.
test_that("a fixed stratum cannot change the observed extreme event", {
  block <- c(1, 1, 1, 2)
  y <- c(-1, 0, 1, 2^60)
  low <- c(1, 0, 0, 1)
  high <- c(0, 0, 1, 1)
  expect_identical(sum(y * low), sum(y * high))

  # Only one of the three choices in the first stratum attains each
  # extreme. The other inclusive tail contains every assignment.
  expect_equal(fastperm_spa_linear(y, low, block, "less")$p.value, 1/3)
  expect_equal(fastperm_spa_linear(y, high, block, "greater")$p.value, 1/3)
  expect_equal(fastperm_spa_linear(y, low, block, "greater")$p.value, 1)
  expect_equal(fastperm_spa_linear(y, high, block, "less")$p.value, 1)
})

test_that("a rounded threshold cannot identify two different extremes", {
  y <- c(-1, 0, 1, 2^60)
  block <- c(1, 1, 1, 2)
  middle <- c(0, 1, 0, 1)
  cg <- fastperm_linear_cgf(y, middle, block)

  # The numeric threshold alone cannot tell which sum the caller
  # meant. The observed middle sum must not be treated as constant.
  for (lower in c(FALSE, TRUE)) {
    expect_error(saddlepoint_tail(cg, 2^60, lower.tail = lower),
                 "precision")
  }
  expect_error(fastperm_spa_linear(y, middle, block, "greater"), "precision")
  expect_error(fastperm_spa_linear(y, middle, block, "less"), "precision")

  # A genuinely constant sum still has probability one in both tails.
  fixed <- fastperm_linear_cgf(c(0, 0, 0, 2^60), middle, block)
  expect_equal(saddlepoint_tail(fixed, 2^60), 1)
  expect_equal(saddlepoint_tail(fixed, 2^60, lower.tail = TRUE), 1)
})
