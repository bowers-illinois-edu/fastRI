# Same single-outcome experiment as timing.R. Profile the existing code
# without changing either sampler or the test statistic.
source("dev/outcome-tests/test-subsets.R")
library(libcoin)
n <- 100000L
B <- 10000L
z <- rep(rep(c(1, 0), each = 25), n/50)
block <- factor(rep(seq_len(n/50), each = 50))
set.seed(63)
y <- rnorm(n)
for (seed in 901:902) {
  methods <- c("generate", "complete", "libcoin")
  if (seed == 902) { methods <- rev(methods) }
  for (method in methods) {
    set.seed(seed)
    p <- NA_real_
    elapsed <- system.time({
      if (method == "libcoin") {
        fit <- LinStatExpCov(matrix(z), matrix(y), block = block, nresample = B)
        p <- doTest(fit, teststat = "scalar", alternative = "greater")$p.value
      } else {
        draw <- subset_batches(z, block, B)
        observed <- drop(crossprod(y, z))
        hits <- 0
        repeat {
          Z <- draw()
          if (is.null(Z)) { break }
          if (method == "complete") {
            hits <- hits + sum(crossprod(y, Z) >= observed)
          }
        }
        if (method == "complete") { p <- (hits + 1)/(B + 1) }
      }
    })
    if (method != "libcoin") {
      if (method == methods[which(methods != "libcoin")[1]]) {
        state <- .Random.seed
      } else {
        stopifnot(identical(state, .Random.seed))
      }
    }
    cat(seed, method, elapsed[["elapsed"]], p, "\n")
  }
}
