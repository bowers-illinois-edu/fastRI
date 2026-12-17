options(keep.source=TRUE)
source("dev/block-benchmark/test-full.R")
n <- 10000
set.seed(63)
X <- matrix(rnorm(n * 5), n)
block <- factor(rep(seq_len(n / 50), each = 50))
z <- rep(rep(c(1,0), each=25), n/50)
tests <- list(RItools=ri$sigma_x_test,fastperm=batched_sigma_x_test(ri))
for (method in names(tests)) {
  set.seed(901)
  file <- tempfile()
  Rprof(file, interval=.001, gc.profiling=TRUE, line.profiling=TRUE)
  result <- tests[[method]](X,block,z,null="simulate",n_simulate=10000)
  Rprof(NULL)
  print(c(method,result$p.value))
  print(head(summaryRprof(file)$by.total,14))
  print(head(summaryRprof(file,lines="show")$by.line[order(-summaryRprof(file,lines="show")$by.line$self.time),],10))
}
