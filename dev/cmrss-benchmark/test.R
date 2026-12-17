# Before timing a new source of assignments, check the ordered null sums,
# p-value, every lower limit and the random numbers left for the next call.
source("dev/cmrss-benchmark/analysis.R")
original <- getFromNamespace("null_stats_cre", "CMRSS")
scores <- lapply(c(2, 6, 10, 30), function(s) {
  list(name = "Stephenson", s = s, scale = FALSE)
})
set.seed(42)
reference <- original(40, 20, scores, nperm = 101)
set.seed(42)
fit <- analyze(40, 101, "native", 1000)
stopifnot(nrow(fit$bounds) == 40, is.finite(fit$test$p.value),
          any(is.finite(fit$bounds$lower)))
state <- .Random.seed
for (size in c(1, 10, 101)) {
  set.seed(42)
  sums <- from_fastperm(40, 20, scores, nperm = 101, chunk_size = size)
  stopifnot(identical(reference, sums))
  set.seed(42)
  candidate <- analyze(40, 101, "fastperm", size)
  stopifnot(identical(state, .Random.seed), identical(fit$test, candidate$test),
            identical(fit$bounds, candidate$bounds))
}
