test_that("complete randomization treats schools equally regardless of size", {
  expect_true("cluster_randomization_batches" %in% getNamespaceExports("fastRI"))
  # Four schools in first appearance order with sizes 3, 1, 2 and 4.
  # Every pair of schools has probability 1/6. Three to seven people
  # can be treated. Keeping five people treated would exclude four pairs.
  id <- c(1, 2, 3, 4, 4, 1, 4, 3, 4, 1)
  school <- factor(c("west", "east", "south", "north")[id],
                   levels = c("unused", "east", "north", "west", "south"))
  z <- as.integer(id %in% c(1, 3))
  possible <- combn(4, 2, function(pair) { as.integer(id %in% pair) })
  keys <- function(G) { as.vector(crossprod(2^(0:9), G)) }
  set.seed(781)
  draw <- fastRI::cluster_randomization_batches(z, school, 6000, storage = "integer",
                                                sampler = "cpp_grouped")
  G <- draw()
  expect_type(G, "integer")
  expect_identical(dim(G), c(10L, 6000L))
  index <- match(keys(G), keys(possible))
  expect_false(anyNA(index))
  expect_setequal(colSums(G), 3:7)
  # An unequal-size school must not be sampled in proportion to enrollment.
  expect_true(all(abs(tabulate(index, 6) - 1000) < 170))
  expect_true(any(keys(G) == keys(matrix(z))))
})

test_that("we draw clusters independently within blocks in the original row order", {
  # Treat one of two schools and two of three, keeping the last two
  # schools fixed in separate blocks. Each of the six assignments is legal.
  id <- c(1:7, 5, 3, 1, 4, 3, 2, 5, 6, 7, 7)
  school <- c("D", "B", "F", "A", "C", "G", "E")[id]
  blocks <- factor(c("b", "a", "b", "a", "a", "c", "d"))
  treated <- c(1, 1, 0, 0, 1, 1, 0)
  z <- treated[id]
  all_sets <- expand.grid(first = c(1, 3), omitted = c(2, 4, 5))
  possible <- vapply(seq_len(6), function(i) {
    as.integer(id %in% c(all_sets$first[i], setdiff(c(2, 4, 5), all_sets$omitted[i]), 6))
  }, integer(length(id)))
  codes <- function(x) { as.vector(crossprod(2^(seq_along(id) - 1), x)) }
  scores <- cbind(tied = seq_along(id) %% 3, signed = seq_along(id) - 9)
  for (method in c("R", "cpp", "cpp_pairs", "cpp_smaller", "cpp_auto", "cpp_rule",
                   "cpp_grouped")) {
    set.seed(782)
    direct <- blocked_randomization_batches(treated, blocks, 113, sampler = method)()
    after <- .GlobalEnv$.Random.seed
    set.seed(782)
    draw <- cluster_randomization_batches(z, school, 113, strata = blocks[id],
                                          batch_size = 50, sampler = method)
    expect_identical(draw(0), matrix(numeric(), length(id), 0))
    actual <- cbind(draw(13), draw(), draw())
    expect_null(draw())
    expect_identical(draw(0), matrix(numeric(), length(id), 0))
    expect_identical(actual, direct[id, , drop = FALSE])
    expect_setequal(codes(actual), codes(possible))
    expect_identical(.GlobalEnv$.Random.seed, after)
    if (method != "R") {
      set.seed(782)
      sums <- sample_rank_sums(scores, z, 113, blocks[id], method, clusters = school)
      expect_identical(sums, crossprod(actual, scores))
      expect_identical(.GlobalEnv$.Random.seed, after)
    }
  }
})

test_that("grouped positions refer to clusters, even with unequal enrollments", {
  id <- c(1:820, 820:1, 3:17)
  z <- id <= 4
  # Distinct numeric identifiers can print alike. They must stay separate.
  schools <- 1e15 + id
  set.seed(783)
  expected <- complete_randomization_batches(820, 4, 47, sampler = "cpp_grouped")()
  after <- .GlobalEnv$.Random.seed
  set.seed(783)
  draw <- cluster_randomization_batches(z, schools, 47, sampler = "cpp_grouped")
  expect_identical(draw(), expected[id, ])
  expect_identical(.GlobalEnv$.Random.seed, after)
  set.seed(783)
  sums <- sample_rank_sums(rep(1, length(z)), z, 47, sampler = "cpp_grouped",
                           clusters = schools)
  expect_identical(sums[, 1], colSums(expected[id, ]))
  expect_identical(.GlobalEnv$.Random.seed, after)
})

test_that("cluster batches respect individual row limits and stop on request", {
  id <- rep(1:4, 2500)
  z <- id <= 2
  set.seed(784)
  before <- .GlobalEnv$.Random.seed
  draw <- cluster_randomization_batches(z, id, 1e6)
  expect_error(draw(101), "batch_size")
  expect_identical(.GlobalEnv$.Random.seed, before)
  expect_identical(dim(draw()), c(10000L, 100L))
  set.seed(784)
  empty <- cluster_randomization_batches(z, id, 0)
  expect_null(empty())
  fixed <- cluster_randomization_batches(z, id, 1, strata = z, sampler = "cpp_grouped")
  expect_identical(fixed(), matrix(as.numeric(z)))
  expect_identical(.GlobalEnv$.Random.seed, before)
  expect_identical(dim(sample_rank_sums(id, z, 0, clusters = id)), c(0L, 1L))
})

test_that("a cluster must have one assignment and one block before drawing", {
  z <- c(1, 0, 1, 0)
  set.seed(785)
  before <- .GlobalEnv$.Random.seed
  for (make in list(
    function(id, b) { cluster_randomization_batches(z, id, 3, strata = b) },
    function(id, b) { sample_rank_sums(1:4, z, 3, strata = b, clusters = id) }
  )) {
    for (bad in list(1:3, c(1, 2, NA, 2), matrix(1:4), list(1, 2, 1, 2))) {
      expect_error(make(bad, NULL), "cluster")
    }
    expect_error(make(c(1, 1, 2, 2), NULL), "treatment")
    expect_error(make(c(1, 2, 1, 2), 1:4), "strata|block")
    expect_error(make(c(1, 2, 1, 2), c(1, 2, NA, 2)), "strata|block")
    expect_error(make(c(1, 2, 1, 2), c(1, 2)), "strata|block")
  }
  expect_identical(.GlobalEnv$.Random.seed, before)
})

test_that("validate scores before adding and allow only safe possible treated sums", {
  # One school has two pupils. Even when it is observed in control,
  # the design can treat it. Scores add over pupils, not school means.
  z <- c(1, 0, 0)
  id <- c(1, 2, 2)
  expect_error(sample_rank_sums(c(0, 0.5, 0.5), z, 1, clusters = id), "whole")
  expect_error(sample_rank_sums(c(0, 2^52, 2^52), z, 1, clusters = id), "2\\^53")
  # The two high scores are in mutually exclusive schools. The actual
  # absolute sum is always below 2^53 even though their sum is larger.
  scores <- c(2^52, 2^52, 1)
  set.seed(786)
  G <- cluster_randomization_batches(z, id, 23, sampler = "cpp")()
  set.seed(786)
  expect_identical(sample_rank_sums(scores, z, 23, clusters = id),
                   crossprod(G, scores))
})
test_that("score limits follow the possible treated clusters within each block", {
  z <- rep(1:0, 2)
  b <- rep(1:2, each = 2)
  # Only one of the first two schools can be treated. Moving the second
  # high score to the other pair makes the larger sum possible.
  x <- c(2^52, 2^52, 0, 0)
  s <- sample_rank_sums(x, z, 12, b, clusters = 1:4)
  expect_true(all(s == 2^52))
  expect_error(sample_rank_sums(x[c(1, 3, 2, 4)], z, 12, b, clusters = 1:4), "2\\^53")
  expect_error(sample_rank_sums(c(0, 2^52, -2^52), c(1, 0, 0), 1,
                                clusters = c(1, 2, 2)), "2\\^53")
  # The cluster total can exceed R's largest integer while remaining exact.
  s <- sample_rank_sums(rep(1500000000L, 2), c(1, 1), 3, clusters = c("A", "A"))
  expect_identical(s, matrix(3000000000, 3, 1))
})

test_that("classed numeric labels keep distinct clusters and blocks separate", {
  # Both pairs of identifiers can print alike despite distinct stored
  # values. A merged pair of blocks would permit zero or two treated
  # schools in the second district. Its treated sum must always be one.
  times <- as.POSIXct("2026-01-01 00:00:00", tz = "UTC") + c(0.125, 0.375)
  for (labels in list(I(1e15 + 0:1), times)) {
    districts <- labels[c(1, 1, 2, 2)]
    z <- c(1, 0, 1, 0)
    set.seed(788)
    draw <- cluster_randomization_batches(z, 1:4, 61, districts, sampler = "cpp_grouped")
    G <- draw()
    expect_true(all(G[1, ] + G[2, ] == 1))
    expect_true(all(G[3, ] + G[4, ] == 1))
    sums <- sample_rank_sums(c(0, 0, 1, 1), z, 61, districts, clusters = 1:4)
    expect_identical(sums, matrix(1, 61, 1))
    # The same identifiers can also name schools within one district.
    schools <- labels[c(1, 2, 1, 2)]
    H <- cluster_randomization_batches(z, schools, 61, sampler = "cpp")()
    expect_true(all(H[1, ] == H[3, ] & H[1, ] + H[2, ] == 1))
    expect_true(all(sample_rank_sums(1:4, z, 61, clusters = schools) %in% c(4, 6)))
    expect_error(cluster_randomization_batches(z, c(1, 2, 1, 2), 1, districts),
                 "strata|block")
  }
})
