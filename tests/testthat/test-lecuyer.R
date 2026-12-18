# riposte sets L'Ecuyer-CMRG and requests cpp_smaller. Pin the
# assignments to base R's draws, including which units receive treatment
# when two assignments have the same sum. Leave the caller's RNG intact.
test_that("riposte's generator reproduces the same assignments and inclusive tails", {
  old_seed <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  old_kind <- RNGkind()
  on.exit({
    do.call(RNGkind, as.list(old_kind))
    if (is.null(old_seed)) {
      rm(".Random.seed", envir = .GlobalEnv)
    } else {
      assign(".Random.seed", old_seed, envir = .GlobalEnv)
    }
  }, add = TRUE)
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")

  # Treat one school in each pair and two of three in the other
  # block. The first pair in factor order starts in the third row.
  b <- factor(c("triple", "b", "a", "triple", "b", "a", "triple"),
              levels = c("a", "b", "triple"))
  z <- c(1, 0, 1, 1, 1, 0, 0)
  B <- 101L
  set.seed(719)
  expected <- replicate(B, {
    # The two low bits select one of (3,6) and one of (2,5).
    word <- sample.int(2^30, 1, replace = TRUE) - 1
    a <- c(3, 6)[1 + word %% 2]
    second <- c(2, 5)[1 + (word %/% 2) %% 2]
    # The three subsets in binary order omit 7, 4 or 1.
    omit <- c(7, 4, 1)[sample.int(3, 1, replace = TRUE)]
    as.numeric(1:7 %in% c(a, second, setdiff(c(1, 4, 7), omit)))
  })
  after <- .GlobalEnv$.Random.seed
  expect_equal(ncol(unique(expected, MARGIN = 2)), 12L)
  expect_gt(sum(colSums(expected != z) == 0), 1L)

  set.seed(719)
  draw <- blocked_randomization_batches(z, b, B, batch_size = 50L,
                                         sampler = "cpp_smaller")
  expect_identical(cbind(draw(), draw(), draw()), expected)
  expect_null(draw())
  expect_identical(.GlobalEnv$.Random.seed, after)

  # Repeat with unequal school sizes. Every pupil in a school must
  # get its assignment even when rows from other schools intervene.
  school <- c(1:7, 4, 3, 6, 4, 1)
  people <- expected[school, ]
  set.seed(719)
  draw <- cluster_randomization_batches(z[school], school, B,
                                        strata = b[school], sampler = "cpp_smaller")
  expect_identical(draw(), people)
  expect_identical(.GlobalEnv$.Random.seed, after)

  scores <- cbind(value = rep(0:2, 4), id = 2^(0:11))
  # School totals are 2, 1, 4, 2, 1, 2 and 3. The triple adds
  # 4 or 5 and pair b adds 1. We reach the observed 9 exactly
  # when school 3 is treated and school 7 is omitted.
  scores[7, "value"] <- 3
  observed <- sum(scores[, "value"] * z[school])
  expect_equal(observed, 9)
  reference <- crossprod(people, scores)
  expect_true(all(c(-1, 0, 1) %in% sign(reference[, "value"] - observed)))
  set.seed(719)
  sums <- sample_rank_sums(scores, z[school], B, strata = b[school],
                           clusters = school, sampler = "cpp_smaller")
  expect_identical(sums, reference)
  expect_identical(.GlobalEnv$.Random.seed, after)
  expect_identical(sums[, "value"] == observed,
                   expected[3, ] == 1 & expected[7, ] == 0)
  expect_identical(sums[, "value"] >= observed, expected[3, ] == 1)
  expect_equal((1 + sum(sums[, "value"] >= observed)) / (B + 1),
               (1 + sum(expected[3, ])) / (B + 1))
})
