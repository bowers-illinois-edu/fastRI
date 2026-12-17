source("dev/block-benchmark/test-full.R")
block <- factor(rep(1:200,each=50))
z <- rep(rep(c(1,0),each=25),200)
rows <- split(seq_along(z),block)
counts <- as.integer(tapply(z,block,sum))
widths <- lengths(rows,use.names=FALSE)
idx <- rows[[1]]
b <- 1L
for (i in 1:3) {
  print(bench::mark(
    ri = sample.int(length(idx),counts[b]),
    width = sample.int(widths[b],counts[b]),
    fast = sample.int(widths[b],counts[b],replace=FALSE),
    iterations=50000,check=FALSE,memory=FALSE,time_unit="us")[,1:3])
}
set.seed(63)
X <- matrix(rnorm(50000),10000)
for (test in list(ri$sigma_x_test,batched_sigma_x_test(ri))) {
  set.seed(901)
  file <- tempfile()
  Rprofmem(file,threshold=50000)
  a <- test(X,block,z,null="simulate",n_simulate=1000)
  Rprofmem(NULL)
  lines <- grep("^[0-9]",readLines(file),value=TRUE)
  print(head(sort(table(sub(" :.*","",lines)),decreasing=TRUE)))
  print(head(sort(table(sub(" .*","",lines)),decreasing=TRUE)))
  print(head(grep("^8000048 ",lines,value=TRUE),4))
}
