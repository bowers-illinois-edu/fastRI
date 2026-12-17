# From the package root with fastRI installed, run
# Rscript --vanilla dev/test-choosing-an-approximation.R
# Run the examples readers see. These checks belong with the vignette
# because a future improvement may require a new example of failure.

guide <- new.env()
html <- rmarkdown::render(
  "vignettes/choosing-an-approximation.Rmd", envir = guide,
  output_dir = tempdir(), intermediates_dir = tempdir(), quiet = TRUE
)

library(testthat)
library(fastRI)

# After removing table markup, look for all three entries in order.
# This catches a small p-value printed as zero even if R kept the digits.
page <- paste(readLines(html, warn = FALSE), collapse = " ")
page <- gsub("[[:space:]]+", " ", gsub("<[^>]*>", " ", page))

# Compare the numbers in each example to an independent calculation.
# Check ratios so even the smallest probability cannot pass as zero.
check_example <- function(row, exact, observed, mu, variance, gaps, high,
                          extra = numeric()) {
  # Rebuild the design independently of the vignette's data layout.
  # Each high index identifies a pair with its larger score treated.
  selected <- seq_along(gaps) %in% high
  score <- c(rbind(0, gaps), extra)
  treatment <- c(rbind(!selected, selected), seq_along(extra) == 1)
  block <- c(rep(seq_along(gaps), each = 2), rep(0, length(extra)))
  fit <- fastperm_spa_linear(score, treatment, block, alternative = "greater")
  expect_equal(fit$statistic, observed)
  expect_gt(observed, fit$mean)
  expect_lt(observed, fit$cgf$supmax)
  expect_equal(row[["Saddlepoint"]] / fit$p.value, 1, tolerance = 1e-8)
  printed <- paste(sprintf("%.6g", row), collapse = " ")
  expect_true(grepl(printed, page, fixed = TRUE), info = printed)
  expect_named(row, c("Exact", "Normal", "Saddlepoint"))
  expect_true(all(is.finite(row) & row > 0 & row <= 1))
  expect_equal(row[["Exact"]] / exact, 1, tolerance = 1e-10)
  normal <- pnorm(observed, mu, sqrt(variance), lower.tail = FALSE)
  expect_equal(row[["Normal"]] / normal, 1, tolerance = 1e-10)
}

# In pair i the treated score is 0 or i with equal probability.
# Accumulate the probability of each possible sum rather than using
# psignrank(), which readers use in the vignette.
ranks <- 1:120
mass <- 1
for (i in ranks) {
  zeros <- numeric(i)
  mass <- (c(mass, zeros) + c(zeros, mass)) / 2
}

test_that("both approximations agree closely near the decision threshold", {
  observed <- 5 + sum(78:120)
  exact <- sum(mass[(observed + 1):length(mass)])
  check_example(guide$near, exact, observed,
                sum(ranks) / 2, sum(ranks^2) / 4, ranks, c(5, 78:120))
  expect_gt(exact, 0.045)
  expect_true(all(guide$near < 0.05))
  expect_lt(max(abs(guide$near - exact)), 0.0005)
})

test_that("farther into the same tail the normal error grows in proportion", {
  observed <- sum(46:120)
  exact <- sum(mass[(observed + 1):length(mass)])
  check_example(guide$rare, exact, observed, sum(ranks) / 2,
                sum(ranks^2) / 4, ranks, 46:120)
  expect_gt(exact, 0)
  expect_lt(exact, 1e-9)
  expect_gt(guide$rare[["Normal"]] / exact, 2)
  expect_lt(abs(guide$rare[["Saddlepoint"]] / exact - 1), 0.02)
})

test_that("both approximations fall below 0.05 but the inclusive exact tail exceeds it", {
  exact <- sum(choose(10, 8:10)) / 2^10
  check_example(guide$tied, exact, 8, 5, 10 / 4, rep(1, 10), 1:8)
  expect_equal(sum(guide$totals == 8), choose(10, 8))
  expect_equal(sum(guide$totals > 8), 11)
  expect_length(guide$totals, 2^10)
  expect_gt(exact, 0.05)
  expect_true(all(guide$tied[c("Normal", "Saddlepoint")] < 0.035))
})

test_that("one block can dominate even with ten distinct pair differences", {
  # Only one of 16 choices puts the score 100 in treatment. Then
  # every pair allocation except ten zeros reaches 101.
  exact <- (1 - 2^-10) / 16
  mu <- 100 / 16 + sum(1:10) / 2
  variance <- 100^2 * 15 / 16^2 + sum((1:10)^2) / 4
  check_example(guide$mixed, exact, 101, mu, variance, 1:10, 1, c(100, rep(0, 15)))
  expect_length(guide$mixed_totals, 16 * 2^10)
  expect_equal(sum(guide$mixed_totals >= 101), 1023)
  expect_gt(exact, 0.05)
  expect_lt(guide$mixed[["Normal"]], 0.01)
})

test_that("a half-unit correction changes only one of the two decisions", {
  # Each statistic takes integer values. Moving the normal threshold
  # half a unit helps with equality at 8 but cannot fill a gap of 44 sums.
  binary <- pnorm(7.5, 5, sqrt(10 / 4), lower.tail = FALSE)
  mixed_sd <- sqrt(100^2 * 15 / 16^2 + sum((1:10)^2) / 4)
  dominant <- pnorm(100.5, 100 / 16 + sum(1:10) / 2, mixed_sd, lower.tail = FALSE)
  expect_equal(guide$corrected_tied, binary)
  expect_equal(guide$corrected_mixed, dominant)
  expect_gt(binary, 0.05)
  expect_lt(dominant, 0.01)
  expect_equal(sort(unique(as.numeric(guide$mixed_totals))), c(0:55, 100:155))
  expect_equal(mean(guide$mixed_totals == 101), 1 / (16 * 2^10))
})
