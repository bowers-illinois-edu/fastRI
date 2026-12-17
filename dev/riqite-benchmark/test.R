# Before timing, verify every sum on a small example. A final short batch
# must not change the ordered sums or use extra random numbers.
source("dev/riqite-benchmark/analysis.R")
set.seed(34)
reference <- analyze(40, 203, "native")
state <- .Random.seed
stopifnot(reference$p > 0, reference$p < 1, length(reference$lower) == 40,
          any(is.finite(reference$lower)))
for (method in c("split", "fastperm")) {
  set.seed(34)
  result <- analyze(40, 203, method, size = 50)
  stopifnot(identical(state, .Random.seed),
            all(RIQITE::whole_compare(result$sums, reference$sums) == 0),
            identical(result$p, reference$p),
            identical(result$lower, reference$lower))
}
