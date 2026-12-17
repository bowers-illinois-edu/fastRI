# For the experiment only. Use the same pair-first order for every
# method. Only cpp_auto and cpp_smaller retain their public meanings.
samplers <- c(direct = "cpp_smaller", fair = "cpp", eighths = "cpp_pairs",
              current = "cpp_auto", rule = "cpp_rule")

design <- function(widths, counts, interleave = FALSE) {
  stopifnot(length(counts) == length(widths))
  id <- rep(seq_along(widths), widths)
  z <- as.numeric(sequence(widths) <= counts[id])
  order_rows <- if (interleave) { order(sequence(widths)) } else { seq_along(z) }
  # Reset for every design so all allocations of the same total size
  # use the same tied outcomes as in the previous experiments.
  set.seed(63)
  y <- as.numeric(3L - sample.int(5, length(z), replace = TRUE))
  list(z = z[order_rows], block = factor(id[order_rows]), y = y)
}

designs <- function() {
  cases <- list()
  # Alternate widths and which arm is smaller. Visit both endpoints
  # early so gradual changes in load are not aligned with fractions.
  grid <- list()
  for (n in c(60, 100, 500, 1000)) {
    counts <- if (n == 60) { 18:27 } else { (30:45) * n / 100 }
    grid[[as.character(n)]] <- as.vector(rbind(counts, n - counts))
  }
  for (j in as.vector(rbind(1:16, 32:17))) {
    for (n in names(grid)) {
      if (j <= length(grid[[n]])) {
        m <- grid[[n]][j]
        k <- switch(n, "60" = 16, "100" = 10, "500" = 2, "1000" = 2)
        cases[[paste(n, m, sep = "-")]] <- design(rep(as.integer(n), k), rep(m, k))
      }
    }
  }
  cases$previous <- design(rep(c(2,57,61,100,80,100,100), 20),
                           rep(c(1,26,33,45,64,55,40), 20))
  widths <- c(2,60,60,100,100,500,500,1000,1000)
  cases$interior <- design(widths, c(1,24,36,37,63,190,310,400,600), TRUE)
  cases$boundary <- design(widths, c(1,19,34,32,57,159,284,319,569), TRUE)
  cases
}

trial <- function(method, y, z, labels, B) {
  if (method == "libcoin") {
    fit <- libcoin::LinStatExpCov(matrix(z), matrix(y), block = labels, nresample = B)
    observed <- as.numeric(fit$LinearStatistic)
    sums <- as.numeric(fit$PermutedLinearStatistic)
    raw <- libcoin::doTest(fit, teststat = "scalar", alternative = "greater")$p.value
    p <- (1 + B * raw) / (B + 1)
  } else {
    observed <- sum(z * y)
    sums <- as.numeric(fastRI::sample_rank_sums(y, z, B, labels, sampler = samplers[[method]]))
    p <- (1 + sum(sums >= observed)) / (B + 1)
  }
  list(sums = sums, observed = observed, ties = sum(sums == observed), p = p)
}
