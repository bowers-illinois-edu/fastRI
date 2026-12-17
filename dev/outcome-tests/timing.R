source("dev/outcome-tests/test-subsets.R")
source("dev/block-benchmark/test-compiled.R")
library(libcoin)
samplers <- list(shuffle = prototype$compiled_blocked_batches, rank = subset_batches)
n <- as.integer(commandArgs(trailingOnly = TRUE)[1])
stopifnot(n %in% c(10000, 100000))
z <- rep(rep(c(1,0),each=25),n/50)
block <- factor(rep(seq_len(n/50),each=50))
set.seed(63)
y <- rnorm(n)
for (B in c(1000,10000)) {
  for (seed in 901:902) {
    methods <- c("shuffle","libcoin","rank")
    if (seed == 902) { methods <- rev(methods) }
    for (method in methods) {
      set.seed(seed)
      elapsed <- system.time({
        if (method == "libcoin") {
          fit <- LinStatExpCov(matrix(z),matrix(y),block=block,nresample=B)
          p <- doTest(fit,teststat="scalar",alternative="greater")$p.value
        } else {
          observed <- drop(crossprod(y,z))
          draw <- samplers[[method]](z,block,B)
          hits <- 0
          repeat {
            Z <- draw()
            if (is.null(Z)) { break }
            hits <- hits + sum(crossprod(y,Z) >= observed)
          }
          p <- (hits+1)/(B+1)
        }
      })
      cat(B,seed,method,elapsed[["elapsed"]],p,"\n")
    }
  }
}
