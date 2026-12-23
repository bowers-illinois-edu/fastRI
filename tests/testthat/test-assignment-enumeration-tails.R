# The callers define these statistics. Keep their calculations separate
# from the source of the columns so we can verify the examples by replay.
village_tail <- function(draw) {
  hits <- 0
  total <- 0
  # Villages 1 to 5 have 10, 20, ..., 50 residents. Villages 6 to 10
  # have 60, 70, ..., 100. With two treated per block the expected
  # treated totals are 2 * 30 and 2 * 80. In the observed assignment
  # we treated villages 4, 5, 6 and 7. The departures in tens are
  # 4 + 5 - 6 = 3 and 6 + 7 - 16 = -3.
  for (i in seq_len(100)) {
    batch <- draw()
    if (is.null(batch)) { break }
    a <- colSums(batch[1:150, , drop = FALSE]) / 10 - 6
    b <- colSums(batch[151:550, , drop = FALSE]) / 10 - 16
    hits <- hits + sum(a^2 + b^2 >= 18)
    total <- total + ncol(batch)
  }
  expect_null(draw())
  expect_equal(total, 100)
  # Each assignment gets the same weight even in a short final batch.
  hits / total
}

test_that("the village tail counts all assignments that give the same statistic", {
  set.seed(820)
  village <- rep(1:10, times = 10 * (1:10))
  treated <- as.numeric(1:10 %in% 4:7)
  b <- 1 + (village > 5)
  reference <- enum_reference(treated, list(1:5, 6:10))[village, ]
  expect_equal(ncol(reference), 10 * 10)
  expect_equal(range(colSums(reference)), c(160, 280))
  # Only the two smallest or two largest villages in each block give
  # an absolute departure of 3. All four resulting assignments tie.
  expect_equal(village_tail(assignment_batches(reference, 32)), 4 / 100)
  z <- treated[village]
  enum_check(z, reference, c(1, 32, 100), strata = b, clusters = village)
  for (width in c(1, 32, 100)) {
    draw <- enum_batches(z, width, strata = b, clusters = village)
    expect_equal(village_tail(draw), 4 / 100)
  }
})

# The adjusted four-school example in riposte. Refit a ridge regression
# on each control pair. With penalty 1/2 the slope is dx*dy/(dx^2 + 1).
# The intercept drops out of the centered treated sum.
school_refit <- function(z) {
  x <- 0:3
  y <- c(1.25, 2.25, 3.25, 6.25)
  dx <- diff(x[z == 0])
  dy <- diff(y[z == 0])
  slope <- dx * dy / (dx^2 + 1)
  sum((z - 1/2) * (y - slope * x))
}

test_that("each refit uses the same schools for both scores, including ties", {
  set.seed(821)
  # In AB, AC, AD, BC, BD, CD order the adjusted sums are
  # 0, -2/5, 1, -1, 6/5 and 2. AD and BC tie in absolute value.
  # Retain the signs and the corresponding unadjusted sums too.
  z <- c(1, 0, 0, 1)
  actual <- enum_check(z, enum_reference(z), c(1, 4, 6))
  raw <- drop(crossprod(actual, c(1.25, 2.25, 3.25, 6.25)))
  adjusted <- apply(actual, 2, school_refit)
  expect_equal(raw, c(3.5, 4.5, 7.5, 5.5, 8.5, 9.5))
  expect_equal(adjusted, c(0, -2/5, 1, -1, 6/5, 2), tolerance = 1e-14)
  expect_equal(mean(abs(adjusted) >= abs(school_refit(z))), 4 / 6)
})
