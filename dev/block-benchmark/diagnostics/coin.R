library(coin)
source("dev/block-benchmark/test-full.R")
for (n in c(10000,100000)) {
  set.seed(if (n == 10000) { 63 } else { 102 })
  X <- matrix(rnorm(n*5),n)
  block <- factor(rep(seq_len(n/50),each=50))
  z <- rep(rep(c(1,0),each=25),n/50)
  observed <- ri$sigma_x_test(X,block,z,null="simulate",n_simulate=2)$statistic
  for (B in c(1000,10000)) {
    for (seed in 901:902) {
      set.seed(seed)
      tm <- system.time({
        a <- independence_test(X ~ z | block, teststat="quadratic",
                               distribution=approximate(nresample=B))
        p <- as.numeric(pvalue(a))
      })
      stopifnot(isTRUE(all.equal(as.numeric(statistic(a)),observed*4/n)))
      cat(n,B,seed,tm[["elapsed"]],p,as.numeric(statistic(a)),observed,"\n")
    }
  }
}
