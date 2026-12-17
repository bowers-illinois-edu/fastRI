source("dev/block-benchmark/test-full.R")
set.seed(63)
X <- matrix(rnorm(50000),10000)
block <- factor(rep(1:200,each=50))
z <- rep(rep(c(1,0),each=25),200)
for (seed in 901:903) {
  set.seed(seed)
  order <- sample(c(0,1,5,10,25,100))
  for (size in order) {
    test <- if (size==0) { ri$sigma_x_test } else { batched_sigma_x_test(ri,size) }
    set.seed(seed)
    tm <- system.time({a <- test(X,block,z,null="simulate",n_simulate=2000)})
    if (size==order[1]) { scores <- a$null_draws }
    stopifnot(identical(scores,a$null_draws))
    cat(seed,size,tm[["elapsed"]],a$p.value,"\n")
  }
}
