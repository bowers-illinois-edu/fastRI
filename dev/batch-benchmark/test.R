# Run from fastperm's root. The first two draws have rank sums 3 and 7.
# Check both calculations before using either to compare batch sizes.
source("R/assignment-batches.R")
source("R/complete-randomization.R")
source(file.path(Sys.getenv("RIQITE_R", "../RIQITE/R"), "whole_numbers.R"))
source("dev/batch-benchmark/workload.R")
for (method in c("direct", "whole")) {
  score <- rank_sum_function(4, method)
  stopifnot(identical(score(cbind(c(1, 1, 0, 0), c(0, 0, 1, 1))), c(3, 7)))
  set.seed(17)
  expected <- replicate(11, { sum(sample.int(10, 5)) })
  set.seed(17)
  result <- run_draws(10, 11, 5, method)
  stopifnot(identical(result$sums, as.numeric(expected)))
  stopifnot(result$p == (1 + sum(expected >= sum(c(2, 4, 6, 8, 10)))) / 12)
}
