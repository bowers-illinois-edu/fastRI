# Diagnostic only. Never use R's old rounding method for inference.
source("dev/block-benchmark/test-compiled.R")
block <- factor(rep(1:200,each=50))
z <- rep(rep(c(1,0),each=25),200)
for (seed in 901:902) {
  kinds <- c("Rejection","Rounding")
  if (seed == 902) { kinds <- rev(kinds) }
  for (kind in kinds) {
    set.seed(seed,sample.kind=kind)
    tm <- system.time({
      draw <- prototype$compiled_blocked_batches(z,block,10000)
      delivered <- 0
      while (delivered < 10000) {
        delivered <- delivered + ncol(draw())
      }
    })
    stopifnot(delivered == 10000, is.null(draw()))
    cat(seed,kind,tm[["elapsed"]],"\n")
  }
}
