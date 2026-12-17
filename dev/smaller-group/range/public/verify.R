# Run after timing. Recover each inclusive tail from the stored sums.
# For mixed strata, also verify every simulated sum from assignment
# columns and check the treated count in each stratum on every draw.
library(fastRI)
stopifnot(normalizePath(find.package("fastRI")) ==
          normalizePath(file.path("current", "fastRI")))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(63)
scores <- as.numeric(3L - sample.int(5, 10000, replace = TRUE))
sizes <- rep(c(2, 57, 61, 100, 80, 100, 100), 20)
treated <- rep(c(1, 26, 33, 45, 64, 55, 40), 20)
block <- factor(rep(seq_along(sizes), sizes))
z <- as.integer(sequence(sizes) <= rep(treated, sizes))
runs <- read.csv("times.csv")
stopifnot(nrow(runs) == 288)
verified <- 0L
for (i in seq_len(nrow(runs))) {
  x <- runs[i, ]
  name <- paste(x$treated, x$B, x$seed, x$method, sep = "-")
  stored <- readRDS(file.path("draws", paste0(name, ".rds")))
  mixed <- x$design == "other"
  observed <- if (mixed) { sum(scores * z) } else { sum(scores[seq_len(x$treated)]) }
  stopifnot(length(stored[[1]]) == x$B, x$observed == observed,
            x$ties == sum(stored[[1]] == observed),
            x$hits == sum(stored[[1]] >= observed))
  if (mixed && x$method == "cpp_auto") {
    set.seed(x$seed)
    draw <- blocked_randomization_batches(z, block, x$B, sampler = "cpp_auto")
    for (first in seq.int(1L, x$B, by = 100L)) {
      labels <- draw()
      index <- first:(first + 99L)
      stopifnot(all(rowsum(labels, block) == treated),
                identical(drop(crossprod(labels, scores)), stored[[1]][index]))
      verified <- verified + ncol(labels)
    }
    stopifnot(is.null(draw()), identical(.Random.seed, stored[[2]]))
  }
}
stopifnot(verified == 66000)
cat("Verified", nrow(runs), "tails and", verified, "mixed assignments\n")
