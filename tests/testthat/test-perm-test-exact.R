test_that("the observed assignment counts once under complete and blocked designs", {
  test <- getExportedValue("fastRI", "perm_test")
  y <- c(0, 1, 2, 4)
  z <- c(1, 0, 0, 1)

  # The variance of a pair is half its squared difference. In the
  # order AB, AC, AD, BC, BD, CD twice the variance difference is
  # -3, -5, 15, -15, 5, 3. Only the observed pair AD reaches 15.
  expect_equal(perm_variance_diff(y, z), 15 / 2)
  set.seed(763)
  before <- .GlobalEnv$.Random.seed
  result <- test(outcome = y, treatment = z, statistic = perm_variance_diff,
                 method = "exact", alternative = "greater")
  expect_identical(.GlobalEnv$.Random.seed, before)
  expect_perm_counts(result, 15 / 2, strict = 0, ties = 1, total = 6)
  expect_identical(result$method, "exact")
  expect_identical(result$alternative, "greater")
  expect_null(result$center)
  expect_null(result$nperm)
  expect_null(result$sampler)

  # One member of each pair is treated. Both AC and BD remain
  # possible, but AB and CD are excluded. An explicit NA level is
  # a real block. Dropping it would lose the second pair.
  block <- addNA(factor(c("first", "first", NA, NA)))
  blocked <- test(y, z, statistic = perm_variance_diff, strata = block,
                  method = "exact", alternative = "greater")
  expect_perm_counts(blocked, 15 / 2, strict = 0, ties = 1, total = 4)
})

test_that("unequal schools stay together while pupil arm sizes change", {
  test <- getExportedValue("fastRI", "perm_test")
  # Interleave the pupils. Schools A through D have outcomes
  # (0), (0,2), (-1,5), (3,4,5). We treat A and D.
  school <- c("A", "B", "C", "D", "B", "C", "D", "D")
  district <- ifelse(school %in% c("A", "B"), 1, 2)
  y <- c(0, 0, -1, 3, 2, 5, 4, 5)
  z <- school %in% c("A", "D")
  names(z) <- paste0("pupil", seq_along(z))

  # With n pupils, sum S and sum of squares Q, the sample variance
  # is (n*Q-S^2)/(n*(n-1)). In AB, AC, AD, BC, BD, CD order the
  # differences are -73/15, 199/30, -7/3, 7/3, -199/30, 73/15.
  # AC, BC and CD exceed AD. With districts only AC and BC do.
  for (blocked in c(FALSE, TRUE)) {
    sets <- if (blocked) { c("AC", "BC", "AD", "BD") } else {
      c("AB", "AC", "AD", "BC", "BD", "CD")
    }
    expected <- treated_columns(school, sets)
    for (width in c(1, 3, 10)) {
      calls <- list()
      record <- function(outcomes, labels) {
        stopifnot(identical(outcomes, y), is.numeric(labels),
                  is.null(attributes(labels)), length(labels) == length(y))
        calls[[length(calls) + 1L]] <<- as.numeric(labels)
        perm_variance_diff(outcomes, labels)
      }
      result <- test(y, z, statistic = record, method = "exact",
                     alternative = "greater", clusters = school,
                     strata = if (blocked) { district } else { NULL },
                     batch_size = width)
      # A short final batch must not have the same weight as a full
      # batch. Check the assignments as well as the resulting p-value.
      expect_identical(enum_sorted(do.call(cbind, calls)), enum_sorted(expected))
      expect_perm_counts(result, -7 / 3, strict = if (blocked) { 2 } else { 3 },
                         ties = 1, total = length(sets))
      expect_equal(result$batch_size, width)
    }
  }
})

test_that("a two-sided test compares distances from the specified reference", {
  test <- getExportedValue("fastRI", "perm_test")
  treated <- function(y, z) { y[z == 1] }
  # With one person treated the mean of possible treated outcomes is
  # (1+3+5+7)/4 = 4. From 4 the distances are 3, 1, 1, 3. Only 1
  # and 7 are as far away as the observed 7. From zero only 7 is.
  y <- c(1, 3, 5, 7)
  z <- c(0, 0, 0, 1)
  around <- function(ref) {
    test(y, z, statistic = treated, method = "exact",
         alternative = "two.sided", center = ref)
  }
  result <- around(4)
  expect_identical(result$alternative, "two.sided")
  expect_equal(result$center, 4)
  expect_perm_counts(result, 7, strict = 0, ties = 2, total = 4)
  expect_perm_counts(around(0), 7, strict = 0, ties = 1, total = 4)

  # The null mean is zero. For -1, -1, 2 only 2 is at distance
  # at least 2. Doubling the smaller inclusive tail would give 2/3.
  asymmetric <- test(c(-1, -1, 2), c(0, 0, 1), statistic = treated,
                     method = "exact", alternative = "two.sided", center = 0)
  expect_perm_counts(asymmetric, 2, strict = 0, ties = 1, total = 3)
})

test_that("inclusive tails distinguish a tie from the next larger R value", {
  test <- getExportedValue("fastRI", "perm_test")
  y <- c(1, 1, 1 + .Machine$double.eps, 0, -1)
  tail_at_first <- function(side) {
    test(y, c(1, 0, 0, 0, 0), statistic = function(y, z) { y[z == 1] },
         method = "exact", alternative = side)
  }
  # Two values fall below 1. Only one lies above it.
  # A tolerance would count a third tie and inflate the lower tail.
  expect_perm_counts(tail_at_first("less"), 1, strict = 2, ties = 2, total = 5)
  expect_perm_counts(tail_at_first("greater"), 1, strict = 1, ties = 2, total = 5)
  constant <- test(y, c(1, 0, 0, 0, 0), statistic = function(y, z) { sum(z) },
                   method = "exact", alternative = "less")
  expect_perm_counts(constant, 1, strict = 0, ties = 5, total = 5)
})

test_that("two valid integers can be farther apart than R's largest integer", {
  test <- getExportedValue("fastRI", "perm_test")
  # The distances from 2 billion are 4 billion, 2000000001 and 0.
  # Subtracting as integers in R would lose the observed distance.
  y <- c(-2000000000L, -1L, 2000000000L)
  result <- test(y, c(1, 0, 0), statistic = function(y, z) { y[z == 1] },
                 method = "exact", alternative = "two.sided",
                 center = 2000000000L)
  expect_perm_counts(result, -2000000000, strict = 0, ties = 1, total = 3)
})
