# Temporary riposte c6199d6 only. Exercise the actual six-score minimum-p
# computation with all 25 assignments. No Monte Carlo variation here.
library(testthat)
library(riposte)
source("median.R")
reference <- asNamespace("riposte")
candidate <- with_exact_median(reference)

test_that("the middle absolute deviation does not depend on row order", {
  M <- gmp::as.bigz(10)^18
  q <- gmp::as.bigq
  # R stores both M-1 and M-2 as M. The sorted deviations are
  # 0, 0, M-2, M-1, 2M. Check both odd and even sample sizes.
  odd <- q(c(M - 1, M - 2, M * 0, M * 0, 2 * M))
  even <- c(odd, q(3 * M))
  for (order in list(1:5, c(2, 1, 3:5), 5:1)) {
    expect_true(candidate$riposte_exact_median(odd[order]) == q(M - 2))
    expect_true(candidate$riposte_exact_median(even[c(order, 6)]) == q(2 * M - 3, 2))
  }
  expect_true(candidate$riposte_exact_median(c(odd, q(M - 3))) == q(2 * M - 5, 2))
  # A wrong third or fourth entry can change the mean even if the other
  # one is correct. Check each end of the middle pair separately.
  six <- q(M + 1:6, M)
  for (ix in list(c(1, 3, 2, 4, 5, 6), c(1, 2, 3, 5, 4, 6))) {
    expect_true(candidate$riposte_exact_median(six[ix]) == q(2 * M + 7, 2 * M))
  }
  # Noninteger values very close to one another. The true middle
  # value is the third fraction regardless of the order of the inputs.
  ordered <- q(M + 1:5, M)
  expect_true(candidate$riposte_exact_median(ordered[c(5, 1, 4, 3, 2)]) == ordered[3])
  repeated <- q(c(-7, -7, 2, 2, 3, 9), 3)
  expect_true(candidate$riposte_exact_median(repeated) == q(2, 3))
  expect_true(candidate$riposte_exact_median(q(2, 5)) == q(2, 5))
})

test_that("the same people give the same Huber scores and combined p-value", {
  # Adapted from dev/riposte-sums/check-joint-order.R. Keep the same
  # observed people first when permuting rows. Do not reorder columns.
  y <- rep(c(1, 2, 1e18, 1e18, 3e18), 2)
  block <- factor(rep(1:2, each = 5))
  draws <- rbind(diag(5)[, rep(1:5, 5)], diag(5)[, rep(1:5, each = 5)])
  obs <- which(draws[1, ] == 1 & draws[7, ] == 1)
  assignments <- draws[, c(obs, setdiff(1:25, obs))]
  M <- gmp::as.bigq(gmp::as.bigz(10)^18)
  scale <- gmp::as.bigq(14826, 10000) * (M - 2)
  huber <- (gmp::as.bigq(y[1:5]) - M) / scale
  huber[5] <- gmp::as.bigq(1345, 1000)
  expected <- (huber - sum(huber) / 5)[rep(1:5, 2)]
  evaluate <- function(engine, ix) {
    G <- assignments[ix, ]
    b <- droplevels(block[ix])
    read <- engine$riposte_exact_outcomes(y[ix])
    scores <- engine$riposte_exact_scores(read$value, read$stored, b)
    answer <- engine$riposte_minp(scores, G[, 1], b, draws = G, quadratic = TRUE)
    expect_identical(names(scores), c("raw", "rank", "mean_dist", "mean_rank_dist",
                                      "max_dist", "huber"))
    expect_equal(length(scores$huber), 10)
    expect_identical(names(answer$component_p), c(names(scores), "quadratic"))
    list(p = answer$p.value, components = answer$component_p,
         correct = all(scores$huber == expected[ix]))
  }
  orders <- list(1:10, c(2, 1, 3:10), c(2, 1, 3:5, 7, 6, 8:10),
                 10:1, c(1, 6, 7, 2, 3, 8, 4, 9, 5, 10))
  # Record the unmodified version separately. The first three row orders
  # previously gave 11/25, 10/25 and 11/25. Do not require a bug to persist.
  before <- lapply(orders, function(ix) { evaluate(reference, ix) })
  after <- lapply(orders, function(ix) { evaluate(candidate, ix) })
  for (result in after) {
    expect_true(result$correct)
    expect_identical(result$components, after[[1]]$components)
    expect_equal(result$p, 11 / 25, tolerance = 0)
  }
  print(data.frame(before = vapply(before, "[[", numeric(1), "p"),
                   after = vapply(after, "[[", numeric(1), "p")))
})
