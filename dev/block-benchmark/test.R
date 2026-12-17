# Use interleaved units to catch code that puts the sampled units back
# in block order. A pair and a triple give 2 x 3 possible assignments.
source("dev/block-benchmark/generators.R")
block <- c(1, 2, 1, 2, 2)
z <- c(1, 1, 0, 0, 0)
for (method in c("CMRSS", "riposte", "RItools", "fastperm")) {
  set.seed(123)
  draw <- existing_generator(method, block, z, 20, 20)
  a <- draw(20)
  stopifnot(all(dim(a) == c(5, 20)), all(a %in% c(0, 1)),
            all(colSums(a[block == 1, ]) == 1),
            all(colSums(a[block == 2, ]) == 1))
  set.seed(123)
  draw <- existing_generator(method, block, z, 20, 10)
  b <- cbind(draw(10), draw(10))
  if (method == "fastperm") {
    stopifnot(identical(a, b), is.null(draw(10)))
  }
  cat(method, "same draws after changing batch size:", all(a == b), "\n")
}
