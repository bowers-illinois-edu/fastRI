test_that("complete randomization lists treated subsets in CMRSS order", {
  set.seed(811)
  # CMRSS::assign_CRE(n, m, Inf) uses combn() on the treated group,
  # even when there are fewer controls. Check membership separately.
  for (m in 1:5) {
    z <- as.numeric(1:6 %in% (2:(m + 1)))
    expected <- utils::combn(6, m, function(i) { as.numeric(1:6 %in% i) })
    actual <- enum_check(z, enum_reference(z), c(1, 4, 20))
    expect_identical(unname(actual), expected)
  }
  # Only the two largest ranks give 11. We retain both ways to make 9.
  z <- c(0, 0, 0, 0, 1, 1)
  pairs <- enum_check(z, enum_reference(z), c(4, 15))
  sums <- drop(crossprod(pairs, 1:6))
  expect_equal(mean(sums >= 11), 1 / 15)
  expect_equal(sum(sums == 9), 2)
})

test_that("the observation already contributes to the exact upper tail", {
  # Person 9 has the unique maximum. Adding the observation to the
  # complete list again would change 1/20 to 2/21.
  set.seed(812)
  z <- as.numeric(1:20 == 9)
  y <- 1:20
  y[9] <- 21
  actual <- enum_check(z, diag(20), c(1, 7, 20))
  expect_identical(which(colSums(actual != z) == 0), 9L)
  expect_equal(mean(crossprod(actual, y) >= sum(z * y)), 1 / 20)
})

test_that("each choice in a pair occurs with every choice in a triple", {
  set.seed(813)
  # Interleave a pair, a triple with two treated, a fixed treated
  # block and a fixed control block. The latter rows can matter in a fit.
  block <- factor(c("B", "A", "C", "B", "D", "A", "C", "A", "D"),
                  levels = c("D", "B", "unused", "C", "A"))
  z <- c(0, 1, 1, 1, 0, 0, 1, 1, 0)
  rows <- list(c(1, 4), c(2, 6, 8), c(3, 7), c(5, 9))
  reference <- enum_reference(z, rows)
  expect_equal(ncol(reference), 2 * 3)
  actual <- enum_check(z, reference, c(1, 4, 6), strata = block)
  # Choosing a different observation in the same design must not
  # move that assignment to the front.
  other <- enum_check(reference[, 2], reference, c(2, 5), strata = block)
  expect_identical(actual, other)
})

test_that("distinct block labels that print alike still give four assignments", {
  set.seed(814)
  z <- c(1, 0, 0, 1)
  pair <- c(1, 2, 1, 2)
  reference <- enum_reference(z, list(c(1, 3), c(2, 4)))
  for (offset in list(0, 1i)) {
    ids <- 1e15 + (pair - 1) + offset
    enum_check(z, reference, c(1, 3), strata = ids)
  }
})

test_that("a fixed design gives one assignment, including all original rows", {
  set.seed(815)
  for (z in list(0, 1, rep(0, 4), rep(1, 4))) {
    enum_check(z, matrix(z), c(1, 3))
  }
  z <- c(1, 0, 1, 0)
  enum_check(z, matrix(z), c(1, 3), strata = z)
  enum_check(z, matrix(z), c(1, 3), strata = z, clusters = c(4, 3, 4, 3))
})

test_that("complete randomization of schools fixes schools treated, not enrollment", {
  set.seed(816)
  # Interleaved pupils in four schools of sizes 3, 1, 2 and 4.
  # Equal enrollment totals can come from different school pairs.
  id <- c(1:4, 4, 1, 4, 3, 4, 1)
  school <- factor(c("D", "B", "C", "A")[id], levels = c("A", "B", "C", "D", "E"))
  treated <- c(1, 0, 1, 0)
  reference <- enum_reference(treated)[id, , drop = FALSE]
  actual <- enum_check(treated[id], reference, c(1, 4, 6), clusters = school)
  expect_equal(sort(colSums(actual)), c(3, 4, 5, 5, 6, 7))
})

test_that("blocked schools retain unequal treatment fractions and fixed districts", {
  set.seed(817)
  # One of two schools, two of three, one always treated and one
  # always in control. Large school IDs can coincide as text.
  id <- c(1:7, 5, 3, 1, 4, 3, 2, 5, 6, 7, 7)
  treated <- c(1, 1, 0, 0, 1, 1, 0)
  district <- c(2, 1, 2, 1, 1, 3, 4)
  rows <- list(c(1, 3), c(2, 4, 5), 6, 7)
  schools <- enum_reference(treated, rows)
  expect_equal(ncol(schools), 6)
  enum_check(treated[id], schools[id, ], c(1, 2, 5, 6),
             strata = 1e15 + district[id] + 1i, clusters = 1e15 + id)
})

test_that("an explicit factor level retains both members of the second pair", {
  set.seed(822)
  # addNA() assigns a level code to the last two rows. Dropping those
  # rows from the blocks would hold their observed treatment fixed.
  block <- addNA(factor(c("A", "A", NA, NA)))
  z <- c(1, 0, 0, 1)
  reference <- enum_reference(z, list(1:2, 3:4))
  actual <- enum_check(z, reference, c(1, 3), strata = block)
  # Only the observed assignment treats both people with score 1.
  expect_equal(mean(crossprod(actual, c(1, 0, 0, 1)) >= 2), 1 / 4)

  school <- c(1:4, 3, 4, 1)
  enum_check(z[school], reference[school, ], c(2, 4),
             strata = block[school], clusters = school)
  # A missing code is still an error, even with an explicit NA level.
  is.na(block)[1] <- TRUE
  expect_error(enum_batches(z, 2, strata = block), "strata|block")
})
