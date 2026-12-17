# Run once against the unmodified library with --save, then compare
# every draw and the state after each call in the isolated build.
library(fastRI)
library(testthat)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
unchanged <- list()
# The largest small block divisible by five still uses numbered subsets.
# The neighboring counts expose accidental rounding of treated fractions.
for (case in list(c(5, 1), c(5, 4), c(55, 22), c(55, 33), c(100, 41),
                  c(100, 59), c(101, 40), c(101, 61), c(10000, 3999),
                  c(10000, 4001), c(10000, 5999), c(10000, 6001),
                  c(100, 45), c(100, 50), c(100, 55))) {
  set.seed(942)
  labels <- complete_randomization_batches(case[1], case[2], 7, sampler = "cpp_auto")()
  unchanged[[paste(case, collapse = "-")]] <- list(labels, .GlobalEnv$.Random.seed)
}
# At 40% and 60% only the private cpp_auto may change its draws.
for (m in c(40, 60)) {
  for (sampler in c("cpp", "cpp_pairs", "cpp_smaller")) {
    set.seed(943)
    labels <- blocked_randomization_batches(1:100 <= m, rep(1, 100), 11,
                                            sampler = sampler)()
    unchanged[[paste(sampler, m)]] <- list(labels, .GlobalEnv$.Random.seed)
  }
}
if (identical(commandArgs(TRUE), "--save")) {
  saveRDS(unchanged, "baseline.rds")
} else {
  test_that("the prototype leaves the other seeded draws unchanged", {
    old <- readRDS("baseline.rds")
    expect_identical(names(unchanged), names(old))
    for (key in names(old)) {
      expect_identical(unchanged[[key]], old[[key]], info = key)
    }
  })
}
