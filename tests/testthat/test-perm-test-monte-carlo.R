test_that("no qualifying redraw still gives a positive Monte Carlo p-value", {
  test <- getExportedValue("fastRI", "perm_test")
  # With one of six treated, observe the lowest outcome. For this
  # seed the three independent draws treat people 3, 3 and 5.
  old_kind <- RNGkind()
  on.exit({ do.call(RNGkind, as.list(old_kind)) }, add = TRUE)
  set.seed(702, kind = "Mersenne-Twister", sample.kind = "Rejection")
  result <- test(1:6, c(1, 0, 0, 0, 0, 0), statistic = function(y, z) {
    y[z == 1]
  }, method = "monte_carlo", nperm = 3, alternative = "less")
  expect_perm_counts(result, 1, strict = 0, ties = 1, total = 4)
  expect_identical(result$method, "monte_carlo")
  expect_identical(result$alternative, "less")
  expect_identical(result$sampler, "cpp_rule")
  expect_equal(result$nperm, 3)
  expect_null(result$center)
})

test_that("sampling retains the observation and every independent repeat", {
  test <- getExportedValue("fastRI", "perm_test")
  old_kind <- RNGkind()
  on.exit({ do.call(RNGkind, as.list(old_kind)) }, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  z <- c(1, 0, 0, 1)
  district <- c(1, 1, 2, 2)
  set.seed(731)
  draws <- blocked_randomization_batches(z, district, 9, sampler = "cpp_rule")()
  after <- .GlobalEnv$.Random.seed
  sets <- c("BC", "AD", "BD", "AD", "BC", "BC", "BD", "AC", "AD")
  expect_identical(draws, treated_columns(LETTERS[1:4], sets))

  # Either treat individuals in pairs or treat schools in pairs
  # and measure the variance among pupils. AD is observed in both.
  # For individuals AD is the maximum. For pupils BC and AC exceed
  # AD. The nine draws include three AD repeats and four BC or AC.
  for (clustered in c(FALSE, TRUE)) {
    id <- if (clustered) { c(1:4, 2, 3, 4, 4) } else { 1:4 }
    y <- if (clustered) { c(0, 0, -1, 3, 2, 5, 4, 5) } else { c(0, 1, 2, 4) }
    for (width in c(1, 4, 9)) {
      calls <- list()
      record <- function(y, z) {
        calls[[length(calls) + 1L]] <<- z
        perm_variance_diff(y, z)
      }
      set.seed(731)
      result <- test(y, z[id], statistic = record, strata = district[id],
                     clusters = if (clustered) { id } else { NULL },
                     method = "monte_carlo", nperm = 9,
                     alternative = "greater", batch_size = width)
      expect_identical(.GlobalEnv$.Random.seed, after)
      expect_equal(do.call(cbind, calls), unname(cbind(z, draws)[id, ]))
      expect_equal(result$batch_size, width)
      if (clustered) {
        expect_perm_counts(result, -7 / 3, strict = 4, ties = 4, total = 10)
      } else {
        expect_perm_counts(result, 15 / 2, strict = 0, ties = 4, total = 10)
      }
    }
  }
})

test_that("unblocked schools use both sides of the same fixed reference", {
  test <- getExportedValue("fastRI", "perm_test")
  # A, B, C, D have totals 1, 2, 4, 9. Every pupil has probability
  # 1/2 of treatment, so the expected treated sum is 16/2 = 8.
  # AC gives 5, BD gives 11. Both are at distance 3 from 8.
  school <- c(1, 2, 3, 4, 2, 4)
  y <- c(1, 1, 4, 3, 1, 6)
  z <- school %in% c(1, 3)
  old_kind <- RNGkind()
  on.exit({ do.call(RNGkind, as.list(old_kind)) }, add = TRUE)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(732)
  draws <- complete_randomization_batches(4, 2, 37, sampler = "cpp_rule")()
  # Compare at the school level without expanding labels to pupils.
  sums <- drop(crossprod(c(1, 2, 4, 9), draws))
  expect_true(any(sums == 5))
  expect_true(any(sums == 11))
  set.seed(732)
  result <- test(y, z, statistic = function(y, z) { sum(y[z == 1]) },
                 method = "monte_carlo", nperm = 37, batch_size = 5,
                 clusters = school, alternative = "two.sided", center = 8)
  expect_equal(result$center, 8)
  expect_perm_counts(result, 5, strict = sum(sums < 5 | sums > 11),
                     ties = 1 + sum(sums %in% c(5, 11)), total = 38)
})

test_that("a failed Monte Carlo fit identifies the draw across batches", {
  test <- getExportedValue("fastRI", "perm_test")
  # At seed 731 the first AC draw is draw 8 in the sequence above.
  # Dropping it or drawing a replacement would change the experiment.
  fail_at_ac <- function(y, z) {
    if (all(z == c(1, 0, 1, 0))) { stop("fit failed") }
    sum(y[z == 1])
  }
  old_kind <- RNGkind()
  on.exit({ do.call(RNGkind, as.list(old_kind)) }, add = TRUE)
  set.seed(731, kind = "Mersenne-Twister", sample.kind = "Rejection")
  expect_error(test(1:4, c(1, 0, 0, 1), statistic = fail_at_ac,
                    strata = c(1, 1, 2, 2), method = "monte_carlo",
                    alternative = "greater", nperm = 9, batch_size = 3),
               "([Dd]raw|[Aa]ssignment)[^0-9]*8\\b")
})
