# One fresh R session per measurement. Load the same libraries for all
# methods so peak process memory includes a comparable starting point.
library(libcoin)
library(fastRI)
source("dev/pair-benchmark/pairs.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
args <- commandArgs(trailingOnly = TRUE)
method <- args[1]
design <- args[2]
n <- as.integer(args[3])
B <- as.integer(args[4])
seed <- as.integer(args[5])
out <- args[6]

# Each 500-unit group outside pairs has 250 treated units.
widths <- c(3L, 3L, 56L, 57L, 58L, 100L, 100L, 123L)
counts <- c(1L, 2L, 12L, 19L, 29L, 10L, 90L, 87L)
npairs <- switch(design, pairs = n / 2, mixed = n / 4, other = 0)
groups <- (n - 2 * npairs) / 500
widths <- c(rep(2L, npairs), rep(widths, groups))
counts <- c(rep(1L, npairs), rep(counts, groups))
block <- factor(rep(seq_along(widths), widths))
z <- as.numeric(sequence(widths) <= rep(counts, widths))
stopifnot(length(z) == n, sum(z) == n / 2)
set.seed(63)
y <- as.numeric(3L - sample.int(5, n, replace = TRUE))

# In all three cases we count ties and add the observed assignment once.
# Record libcoin's own answer separately. It divides by B.
sampler <- switch(method, current = sample_rank_sums, prototype = pair_sums)
set.seed(seed)
time <- system.time({
  if (method == "libcoin") {
    fit <- LinStatExpCov(matrix(z), matrix(y), block = block, nresample = B)
    observed <- fit$LinearStatistic
    sums <- as.numeric(fit$PermutedLinearStatistic)
    native <- doTest(fit, teststat = "scalar", alternative = "greater")$p.value
    p <- (1 + B * native) / (1 + B)
  } else {
    observed <- sum(z * y)
    sums <- as.numeric(sampler(y, z, B, block))
    p <- (1 + sum(sums >= observed)) / (1 + B)
    native <- p
  }
})
state <- .Random.seed
ties <- sum(sums == observed)
hits <- sum(sums > observed) + ties
stopifnot(length(sums) == B, observed == sum(y[z == 1]),
          all(is.finite(sums)), all(sums == trunc(sums)),
          abs(p - (1 + hits) / (1 + B)) < 1e-14)
if (method == "libcoin") {
  stopifnot(abs(native - hits / B) < 1e-14)
}
# Compare ordered sums and the final RNG state without saving assignments.
saveRDS(list(sums, state), paste0(out, ".rds"), compress = FALSE, version = 2)
row <- data.frame(n, design, B, seed, method, elapsed = time[["elapsed"]],
                  observed, hits, ties, p, native)
write.csv(row, paste0(out, ".csv"), row.names = FALSE)
