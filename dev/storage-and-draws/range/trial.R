# These names refer only to the temporary build made by build.sh.
samplers <- c(direct = "cpp_smaller", fair = "cpp", eighths = "cpp_auto")

trial <- function(method, y, z, labels, B) {
  if (method == "libcoin") {
    fit <- libcoin::LinStatExpCov(matrix(z), matrix(y), block = labels, nresample = B)
    observed <- as.numeric(fit$LinearStatistic)
    sums <- as.numeric(fit$PermutedLinearStatistic)
    raw <- libcoin::doTest(fit, teststat = "scalar", alternative = "greater")$p.value
    p <- (1 + B * raw) / (B + 1)
  } else {
    observed <- sum(z * y)
    sums <- as.numeric(fastRI::sample_rank_sums(y, z, B, sampler = samplers[[method]]))
    p <- (1 + sum(sums >= observed)) / (B + 1)
  }
  list(sums = sums, observed = observed, ties = sum(sums == observed), p = p)
}
