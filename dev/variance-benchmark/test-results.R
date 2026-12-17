# Check each machine separately before comparing any times.
library(testthat)
x <- read.csv("results.csv")
test_that("each task has an isolated process peak and complete timing records", {
  ids <- c("complete", "pairs", "mixed", "other")
  methods <- c("R", "cpp", "cpp_smaller", "cpp_auto", "cpp_rule", "cpp_pairs", "private")
  need <- expand.grid(design = ids, sampler = methods, task = c("labels", "test"),
                      B = c(1000, 10000), seed = 901:903, stringsAsFactors = FALSE)
  need <- subset(need, !(design == "complete" & sampler == "cpp_pairs"))
  expect_equal(nrow(x), nrow(need))
  expect_false(anyDuplicated(x[names(need)]) > 0)
  expect_equal(nrow(merge(x, need, by = names(need))), nrow(need))
  expect_true(all(x$elapsed > 0 & x$cpu > 0 & x$peak_mib > 0))
  expect_true(all(x$draws == x$B))
  # One process per task, design, sampler and B. Three seeds share a peak.
  expect_false(anyNA(x$session))
  expect_equal(length(unique(x$session)), 108L)
  expect_true(all(table(x$session) == 3))
  expect_true(all(vapply(split(x, x$session), function(g) {
    nrow(unique(g[c("design", "sampler", "task", "B", "peak_mib")])) == 1
  }, logical(1))))
})

test_that("the same seeded stream is used for labels, testing and verification", {
  d <- merge(subset(x, task == "labels"), subset(x, task == "test"),
             by = c("design", "sampler", "B", "seed"))
  expect_identical(d$rng.x, d$rng.y)
  expect_true(all(d$ties.y <= d$hits.y & d$hits.y <= d$B))
  expect_equal(d$p.y, (d$hits.y + 1) / (d$B + 1), tolerance = 1e-14)
  # The untimed replay must check each draw's relation to the observed
  # value with integer arithmetic, including the treatment of equality.
  expect_identical(d$rng.y, d$replay_rng.y)
  expect_true(all(d$verified.y == d$B))
  expect_true(all(is.na(d$p.x)))
})

test_that("the private conversion changes the ordered draws at 2049", {
  d <- subset(x, design == "complete" & task == "test" & B == 10000)
  a <- subset(d, sampler == "cpp_rule")
  b <- subset(d, sampler == "private")
  expect_false(anyNA(d$first_labels))
  expect_true(any(a$first_labels[order(a$seed)] != b$first_labels[order(b$seed)]))
})
