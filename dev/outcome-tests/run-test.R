# Keep all B scores for the paired comparison, as libcoin does.
run_test <- function(method, z, block, y, B, sampler = "default") {
  if (method == "libcoin") {
    fit <- LinStatExpCov(matrix(z), matrix(y), block = block, nresample = B)
    return(list(p = doTest(fit, teststat = "scalar", alternative = "greater")$p.value))
  }
  direct <- method == "direct"
  if (direct) {
    draw <- direct_batches(z, block, y, B, sampler = sampler)
    observed <- attr(draw, "observed")
  } else {
    draw <- subset_batches(z, block, B, sampler = sampler)
    observed <- drop(crossprod(y, z))
  }
  scores <- numeric(B)
  done <- 0L
  repeat {
    batch <- draw()
    if (is.null(batch)) { break }
    if (!direct) { batch <- as.vector(crossprod(y, batch)) }
    scores[done + seq_along(batch)] <- batch
    done <- done + length(batch)
  }
  stopifnot(done == B)
  tail <- scores >= observed
  list(p = (1 + sum(tail))/(1 + B), scores = scores, tail = tail)
}
