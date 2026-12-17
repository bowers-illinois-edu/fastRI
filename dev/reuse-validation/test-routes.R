library(testthat)
source("designs.R")

test_that("the new studies straddle 2% and include a much smaller group", {
  # Fixed before timing. The largest whole number at 2% of 4096
  # is 81, so the rule must not round up to include 82.
  cases <- studies()
  expect_length(cases, 25)
  for (n in c(2500, 4096, 5000, 12500)) {
    k <- n %/% 50
    for (m in c(n %/% 200, k - 1, k, k + 1, n %/% 25)) {
      a <- cases[[paste(n, m, sep = "_")]]
      expect_equal(a$widths, n)
      expect_equal(a$counts, m)
    }
  }
  check <- function(name, widths, counts) {
    expect_equal(cases[[name]]$widths, widths)
    expect_equal(cases[[name]]$counts, counts)
  }
  check("sparse", c(2500, 4096, 5000), c(12, 20, 25))
  check("edge", c(2500, 4096, 5000), c(50, 81, 100))
  check("alternate", c(5000, 2500, 4096, 2500), c(10, 51, 81, 2490))
  check("mixed", c(2, 2500, 57, 4096, 2500, 56, 5000, 3),
        c(1, 12, 28, 40, 1000, 21, 25, 0))
  check("none", c(1000, 2500, 4096, 5000), c(2, 51, 4095, 5000))
})

# The instrumented copy compiles the same C++ sampler as the private
# build. Checking labels alone cannot show which method actually ran.
dyn.load(paste0("probe", .Platform$dynlib.ext))
trace_draws <- function(widths, counts, scores = TRUE, method = "cpp_smaller") {
  capture.output(invisible(.Call("trace_draws", as.integer(widths),
                                 as.integer(counts), scores, method)))
}

test_that("we restore only for eligible rank sums, even at a boundary", {
  widths <- c(2047, 2048, 2500, 2500, 2500, 4096, 4096, 5000, 5000, 5000)
  counts <- c(1, 40, 49, 50, 51, 81, 82, 4999, 0, 5000)
  # The probe prints the width and treated count of each stratum
  # restored. Two draws must give exactly the same sequence of choices.
  expect_identical(trace_draws(widths, counts),
                   rep(c("2048 40", "2500 49", "2500 50", "4096 81"), 2))
  expect_identical(trace_draws(c(2048, 2048), c(1, 41)), rep("2048 1", 2))
  for (method in c("cpp", "cpp_pairs", "cpp_rule", "cpp_auto")) {
    expect_length(trace_draws(2500, 50, method = method), 0)
  }
  expect_length(trace_draws(widths, counts, FALSE), 0)
  expect_length(trace_draws(c(2500, 4096), c(2499, 4095)), 0)
  expect_identical(trace_draws(c(2, 5000, 2500, 4096), c(1, 10, 51, 81)),
                   rep(c("5000 10", "4096 81"), 2))
})
