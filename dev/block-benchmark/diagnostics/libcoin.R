# Separate diagnostic timings. Reuse the same designs as run-compiled.R.
source("dev/block-benchmark/test-compiled.R")
library(libcoin)
for (n in c(10000,100000)) {
  set.seed(if (n == 10000) { 63 } else { 102 })
  X <- matrix(rnorm(n*5),n)
  block <- factor(rep(seq_len(n/50), each=50))
  z <- rep(rep(c(1,0), each=25),n/50)
  for (seed in 901:902) {
    B <- 10000L
    set.seed(seed)
    gen <- system.time({
      draw <- prototype$compiled_blocked_batches(z,block,B)
      delivered <- 0
      while (delivered < B) {
        delivered <- delivered + ncol(draw())
      }
    })
    stopifnot(delivered == B, is.null(draw()))
    set.seed(seed)
    raw <- system.time({
      moments <- LinStatExpCov(matrix(z),X,block=block,nresample=B)
      answer <- doTest(moments,teststat="quadratic",PermutedStatistics=TRUE)
    })
    stopifnot(length(answer$PermutedStatistics) == B)
    cat(n, B, seed, gen[["elapsed"]],raw[["elapsed"]],answer$TestStatistic,answer$p.value,"\n")
  }
}
