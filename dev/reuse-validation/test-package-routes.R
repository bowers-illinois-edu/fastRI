# This probe prints the size and treated count only when the sampler
# actually restores the list. Equal seeded draws cannot tell us that.
library(testthat)
dyn.load(paste0("probe", .Platform$dynlib.ext))
trace_draws <- function(widths, counts, scores = TRUE, method = "cpp_smaller") {
  capture.output(invisible(.Call("trace_draws", as.integer(widths),
                                 as.integer(counts), scores, method)))
}

test_that("only cpp_smaller rank sums restore at or below 2.5% treated", {
  # 2047 units are too few even with one treated. At 2500 the exact
  # boundary is 62.5, so we must round down. Include equality at 5000.
  widths <- c(2047, 2048, 2048, 2048, 2500, 2500, 2500, 4096, 4096, 5000, 5000)
  counts <- c(1, 40, 51, 52, 51, 62, 63, 102, 103, 125, 126)
  expect_identical(trace_draws(widths, counts),
                   rep(c("2048 40", "2048 51", "2500 51", "2500 62",
                         "4096 102", "5000 125"), 2))
  expect_length(trace_draws(widths, counts, FALSE), 0)
  for (method in c("cpp", "cpp_pairs", "cpp_rule", "cpp_auto")) {
    expect_length(trace_draws(widths, counts, method = method), 0)
  }
  # Sparse controls are not sparse treatment. Fixed strata skip the shuffle.
  expect_length(trace_draws(c(2500, 4096, 5000, 5000), c(2499, 4095, 0, 5000)), 0)
  expect_identical(trace_draws(c(2, 4096, 5000, 2500, 2100, 3),
                               c(1, 102, 126, 62, 2099, 0)),
                   rep(c("4096 102", "2500 62"), 2))
})
