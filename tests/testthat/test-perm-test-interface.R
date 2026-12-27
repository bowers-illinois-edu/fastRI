test_that("outcome and treatment are explicit and design arguments must be named", {
  test <- getExportedValue("fastRI", "perm_test")
  expect_identical(names(formals(test)),
                   c("outcome", "treatment", "...", "statistic", "method",
                     "alternative", "strata", "clusters", "nperm", "center",
                     "batch_size"))
  y <- c(1, 4, 2, 8)
  z <- c(0, 1, 1, 0)
  f <- function(y, z) { sum(y[z == 1]) }
  expect_error(test(y, z, f, method = "exact", alternative = "less"))
  expect_error(test(y, z, statistic = f, alternative = "less"))
  expect_error(test(y, z, statistic = f, method = "exact"))
  expect_error(test(y, z, method = "exact", alternative = "less"))

  # A typo in strata could otherwise turn a blocked experiment into
  # a completely randomized one. Do not forward dots to the statistic.
  run <- function(..., method = "exact", alternative = "less") {
    test(y, z, statistic = f, method = method, alternative = alternative, ...)
  }
  expect_error(run(c(1, 1, 2, 2)))
  expect_error(run(strat = c(1, 1, 2, 2)))
  expect_error(run(cluster = 1:4))
  expect_error(run(method = "ex"))
  expect_error(run(alternative = "l"))
  expect_error(run(nperm = 3))
  expect_error(run(method = "monte_carlo"))
  expect_error(run(center = 0))
  expect_error(run(alternative = "two.sided"))
  for (bad in list(NA_real_, Inf, c(0, 1), "0")) {
    expect_error(run(alternative = "two.sided", center = bad))
  }
  for (bad in list(0, -1, 1.5, Inf, NA_real_, c(2, 3))) {
    expect_error(run(batch_size = bad))
    expect_error(run(method = "monte_carlo", nperm = bad))
  }
})

test_that("the researcher can pass outcome and covariates together without a closure", {
  test <- getExportedValue("fastRI", "perm_test")
  # The function can use a fixed baseline on each reassignment.
  # The three changes are 1, 6 and 3. The observed 3 ties once.
  dat <- data.frame(after = c(6, 8, 4), before = c(5, 2, 1),
                    site = factor(c("A", "B", "A"), levels = c("B", "A", "C")),
                    row.names = c("third", "first", "second"))
  z <- c(0, 0, 1)
  change <- function(y, z) {
    sum((y[, "after"] - y[, "before"])[z == 1])
  }
  for (input in list(dat, as.matrix(dat[, c("after", "before")]))) {
    for (method in c("exact", "monte_carlo")) {
      calls <- 0L
      record <- function(y, z) {
        # Row names, column names, dimensions and factor levels must
        # survive every call, including the observed assignment.
        stopifnot(identical(y, input))
        calls <<- calls + 1L
        change(y, z)
      }
      result <- test(input, z, statistic = record, method = method,
                     nperm = if (method == "exact") { NULL } else { 7 },
                     alternative = "greater", batch_size = 2)
      expect_equal(result$statistic, change(input, z))
      expect_equal(calls, if (method == "exact") { 3 } else { 8 })
      if (method == "exact") {
        expect_perm_counts(result, 3, strict = 1, ties = 1, total = 3)
      }
    }
  }
})

test_that("fastRI cannot remove fixed blocks or recycle misaligned rows", {
  test <- getExportedValue("fastRI", "perm_test")
  for (method in c("exact", "monte_carlo")) {
    run <- function(y = 1:4, z = c(1, 0, 1, 0), ...) {
      test(y, z, statistic = function(y, z) { sum(z) }, method = method,
           nperm = if (method == "exact") { NULL } else { 3 },
           alternative = "greater", ...)
    }
    # Both objects contain four entries but neither has four rows.
    expect_error(run(matrix(1:4, 2, 2)))
    expect_error(run(data.frame(a = 1:2, b = 3:4)))
    expect_error(run(1:2))
    expect_error(run(z = c(1, 0, NA, 0)))
    expect_error(run(z = c(1, 0, 2, 0)))
    expect_error(run(strata = 1:2))
    expect_error(run(clusters = 1:2))
    expect_error(run(strata = c(1, 1, 2, NA)))
    expect_error(run(clusters = c(1, 1, 2, 2))) # Mixed treatment in school 1
    expect_error(run(clusters = c(1, 2, 1, 3), strata = c(1, 1, 2, 2)))
    for (arm in 0:1) {
      expect_error(run(z = c(1, 0, arm, arm),
                       strata = c("West", "West", "East", "East")), "East")
    }
  }
})

test_that("failures identify the observed fit or the offending reassignment", {
  test <- getExportedValue("fastRI", "perm_test")
  run <- function(f) {
    test(1:4, c(1, 0, 0, 0), statistic = f, method = "exact",
         alternative = "greater", batch_size = 2)
  }
  for (bad in list(NULL, numeric(), 1:2, NA_real_, NaN, Inf, "1")) {
    expect_error(run(function(y, z) { bad }), "[Oo]bserved")
  }
  # Person 4 is treated in the last assignment. The message must
  # locate it across batches. Returning a p-value over three would
  # eliminate a possible assignment from the null distribution.
  expect_error(run(function(y, z) {
    if (z[4] == 1) { stop("fit failed") }
    sum(y[z == 1])
  }), "[Aa]ssignment[^0-9]*4\\b")
  expect_error(run(function(y, z) {
    if (z[4] == 1) { return(NA_real_) }
    sum(y[z == 1])
  }), "[Aa]ssignment[^0-9]*4\\b")
})

test_that("enumeration limits stop the test without switching to simulation", {
  test <- getExportedValue("fastRI", "perm_test")
  run <- function(z, ...) {
    test(seq_along(z), z, statistic = function(y, z) { sum(z) },
         method = "exact", alternative = "less", ...)
  }
  # choose(20, 10) = 184756. With 18 schools and nine treated,
  # 48620 assignments fit, but 48620 * 1030 pupil rows exceed 50M.
  expect_error(run(rep(1:0, 10)), "max_assignments|100,?000")
  school <- rep_len(1:18, 1030)
  expect_error(run(school <= 9, clusters = school), "max_labels|50,?000,?000")
  # 48620 * 500 entries fit the overall limit but not 64 MiB at once.
  school <- rep_len(1:18, 500)
  expect_error(run(school <= 9, clusters = school, batch_size = 48620),
               "max_batch_bytes|64 MiB")
})

test_that("default batch size counts pupil rows in both methods", {
  test <- getExportedValue("fastRI", "perm_test")
  # Ten school pairs permit 1024 assignments. At 1500 pupil rows
  # the default admits floor(1000000 / 1500) = 666 per batch.
  school <- rep_len(1:20, 1500)
  district <- rep(1:10, each = 2)[school]
  z <- school %% 2
  for (method in c("exact", "monte_carlo")) {
    result <- test(seq_along(z), z, statistic = function(y, z) { sum(z) },
                   method = method, strata = district, clusters = school,
                   nperm = if (method == "exact") { NULL } else { 1023 },
                   alternative = "greater")
    expect_equal(result$batch_size, 666)
    # Each school has 75 pupils. Exactly 10 schools receive treatment.
    expect_perm_counts(result, 750, strict = 0, ties = 1024, total = 1024)
  }
})

test_that("the original assignment and redraws use the same zeros", {
  test <- getExportedValue("fastRI", "perm_test")
  # Multiplication by -1 can leave a negative sign on each zero.
  # In R, 1/(-0) is -Inf whereas 1/0 is Inf. A researcher could
  # otherwise distinguish the original labels even on an identical draw.
  z <- -1 * c(-1, 0, 0, 0, 0)
  negative_zeros <- function(y, z) { sum(1 / z == -Inf) }
  exact <- test(1:5, z, statistic = negative_zeros, method = "exact",
                alternative = "greater")
  expect_perm_counts(exact, 0, strict = 0, ties = 5, total = 5)
  sampled <- test(1:5, z, statistic = negative_zeros, method = "monte_carlo",
                  alternative = "greater", nperm = 9)
  expect_perm_counts(sampled, 0, strict = 0, ties = 10, total = 10)
})
