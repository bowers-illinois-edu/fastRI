source("dev/outcome-tests/subsets.R")
z <- rep(rep(c(1, 0), each = 25), 2000)
block <- factor(rep(1L, length(z)))
invisible(subset_batches(z, block, 10)())
cat("draws,seed,seconds\n")
for (B in c(1000L, 10000L)) {
  for (seed in 901:903) {
    set.seed(seed)
    elapsed <- system.time({
      draw <- subset_batches(z, block, B)
      for (i in seq_len(B / 10)) {
        stopifnot(identical(dim(draw()), c(100000L, 10L)))
      }
      stopifnot(is.null(draw()))
    })
    cat(B, seed, elapsed[["elapsed"]], sep = ",")
    cat("\n")
    flush(stdout())
  }
}
