# Run on the raw timings of each computer before comparing medians.
library(testthat)
x <- read.csv("times.csv")
test_that("every build gets the same whole tests in the same order per seed", {
  ids <- c(outer(c(2047, 2048, 2049, 2304, 3072, 3640, 3641, 3840, 10922, 10923),
                 c(40, 45), paste, sep = "-"), "2049-25", "mixed")
  expect_setequal(x$id, ids)
  expect_setequal(x$build, c("baseline", "candidate", "switch"))
  expect_setequal(x$seed, 901:903)
  expect_true(all(table(x$build, x$seed, x$id) == 1))
  expect_true(all(x$B == 10000 & x$method == "rule" & x$elapsed > 0 & x$cpu > 0))
  expect_equal(x$p, (1 + x$hits) / 10001, tolerance = 1e-14)
  for (field in c("position", "observed", "units", "treated")) {
    expect_true(all(tapply(x[[field]], list(x$id, x$seed), function(v) {
      length(unique(v)) == 1
    })))
  }
})

test_that("each whole test uses the intended draws, including all ties", {
  # Mixed strata can use different conversions within one assignment.
  d <- subset(x, id != "mixed")
  key <- c("id", "seed")
  a <- subset(d, build == "switch")
  use_new <- d$units %in% c(2049, 2304, 3072, 3640, 10922) & d$id != "2049-25"
  b <- d[d$build == ifelse(use_new, "candidate", "baseline"), ]
  fields <- c(key, "hash", "rng", "hits", "ties")
  sorted <- function(z) {
    out <- z[order(z$id, z$seed), fields]
    rownames(out) <- NULL
    out
  }
  expect_identical(sorted(a), sorted(b))
})

test_that("the design labels describe the data and we loaded distinct builds", {
  d <- subset(x, id != "mixed")
  specs <- do.call(rbind, strsplit(d$id, "-", fixed = TRUE))
  n <- as.integer(specs[, 1])
  expect_equal(d$units, n)
  expect_equal(d$treated, round(n * as.integer(specs[, 2]) / 100))
  expect_true(all(d$strata == 1))
  # At 2049 the candidate changes both starts. If a library path is
  # wrong, agreement with the supposed reference is uninformative.
  for (id in c("2049-40", "2049-25")) {
    part <- d[d$id == id, ]
    a <- subset(part, build == "baseline")
    b <- subset(part, build == "candidate")
    expect_true(any(a$hash[order(a$seed)] != b$hash[order(b$seed)]))
  }
})
