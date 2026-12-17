# Reuse the measured results from the private plans before changing
# the sampler's name. The saved score and seed must match every time.
library(fastRI)
stopifnot(as.character(packageVersion("fastRI")) == "0.0.0.9007")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
folder <- commandArgs(TRUE)[1]
runs <- read.csv(file.path(folder, "results.csv"))
runs <- subset(runs, task == "test" & build != "greedy")
stopifnot(nrow(runs) == 132L)
for (i in seq_len(nrow(runs))) {
  run <- runs[i, ]
  counts <- strsplit(strsplit(run$layout, " ", fixed = TRUE)[[1]], "/", fixed = TRUE)
  sizes <- as.integer(vapply(counts, "[[", character(1), 2))
  treated <- as.integer(vapply(counts, "[[", character(1), 1))
  block <- rep(seq_along(sizes), sizes)[order(sequence(sizes))]
  z <- as.integer(ave(seq_along(block), block, FUN = seq_along) <= treated[block])
  set.seed(63)
  score <- 2 * rank(sample.int(11, length(z), replace = TRUE))
  method <- if (run$build == "baseline") { "cpp_smaller" } else { "cpp_grouped" }
  set.seed(run$seed)
  got <- sample_rank_sums(score, z, run$B, block, method)
  after <- .Random.seed
  old <- readRDS(file.path(folder, "measured", paste0(run$session, ".rds")))
  stopifnot(identical(after, old$after), identical(got[, 1], old$result$sums))
}
print(aggregate(B ~ build, runs, sum))
