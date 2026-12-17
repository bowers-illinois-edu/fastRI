library(testthat)
library(fastRI)
source("designs.R")
source("worker.R")
build <- commandArgs(TRUE)[1]
stopifnot(build %in% c("baseline", "reuse", "rule"),
          normalizePath(find.package("fastRI")) ==
            normalizePath(file.path("..", build, "fastRI")))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

test_that("all three builds preserve each assignment and every tail comparison", {
  # In alternate, a nonreused partial shuffle changes the unit list
  # between two strata that rely on it. It must not contaminate either
  # the next stratum or the next assignment.
  cases <- studies()
  cases$wide <- list(widths = c(2500L, 5000L, 2500L), counts = c(50L, 101L, 50L))
  streams <- list()
  for (id in c("2500_50", "4096_82", "sparse", "edge", "alternate", "mixed", "none", "wide")) {
    layout <- cases[[id]]
    a <- make_study(layout)
    group <- if (is.null(a$block)) { rep(1L, length(a$z)) } else { a$block }
    expect_equal(as.integer(table(group)), layout$widths)
    expect_equal(as.numeric(tapply(a$z, group, sum)), layout$counts)
    if (length(layout$counts) > 1) { expect_true(is.unsorted(group)) }
    set.seed(63)
    score <- 2 * rank(sample.int(11, length(group), replace = TRUE))
    expect_identical(a$score, score)
    set.seed(931)
    draw <- blocked_randomization_batches(a$z, group, 37, 20, "integer", "cpp_smaller")
    z <- cbind(draw(3), draw(), draw())
    after <- .Random.seed
    expect_true(all(z %in% 0:1))
    expect_true(all(rowsum(z, group) == layout$counts))
    expected <- as.vector(crossprod(z, score))
    obs <- sum(score[a$z == 1])
    set.seed(931)
    ans <- measure(a, 37)
    expect_identical(ans$sums, expected)
    expect_identical(after, .Random.seed)
    expect_equal(ans$ties, sum(expected == obs))
    expect_equal(ans$p, (1 + sum(expected >= obs)) / 38)
    set.seed(931)
    replay <- verify(a, 37)
    expect_identical(replay$sums, expected)
    expect_identical(after, .Random.seed)
    # Identity scores recover all assignments from the sums, but
    # would require a huge square matrix. Instead check independent
    # score columns on the same assignments with a split request.
    columns <- cbind(seq_along(group), group, score, group %% 3)
    sums <- function(size) {
      sample_rank_sums(columns, a$z, size, a$block, "cpp_smaller")
    }
    set.seed(931)
    joint <- rbind(sums(1), sums(36))
    expect_identical(joint, crossprod(z, columns))
    expect_identical(.Random.seed, after)
    streams[[id]] <- list(z, joint, after, runif(4))
  }
  if (build == "baseline") {
    saveRDS(streams, "streams.rds")
  } else {
    expect_identical(streams, readRDS("streams.rds"))
  }
})

test_that("the partial shuffle still agrees with sampling positions in R", {
  set.seed(932)
  chosen <- replicate(51, { sample.int(2500, 50) })
  after <- .Random.seed
  a <- make_study(studies()[["2500_50"]])
  set.seed(932)
  expect_identical(measure(a, 51)$sums, apply(chosen, 2, function(i) {
    sum(a$score[i])
  }))
  expect_identical(.Random.seed, after)
  a$score[] <- 2
  expect_equal(measure(a, 51)$p, 1)
})
