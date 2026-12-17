# One fresh R process per measurement. The driver selects a private library.
library(libcoin)
library(fastRI)
stopifnot(normalizePath(find.package("fastRI")) ==
          normalizePath(file.path(Sys.getenv("R_LIBS"), "fastRI")))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
args <- commandArgs(trailingOnly = TRUE)
method <- args[1]
design <- args[2]
n <- as.integer(args[3])
B <- as.integer(args[4])
seed <- as.integer(args[5])
out <- args[6]
task <- args[7]

# Each 500-unit group outside pairs has 250 treated units.
widths <- c(3L, 3L, 56L, 57L, 58L, 100L, 100L, 123L)
counts <- c(1L, 2L, 12L, 19L, 29L, 10L, 90L, 87L)
npairs <- switch(design, pairs = n / 2, mixed = n / 4, other = 0, complete = 0)
groups <- (n - 2 * npairs) / 500
widths <- c(rep(2L, npairs), rep(widths, groups))
counts <- c(rep(1L, npairs), rep(counts, groups))
if (design == "complete") {
  widths <- n
  counts <- 9L * n / 10L
}
block <- factor(rep(seq_along(widths), widths))
z <- as.numeric(sequence(widths) <= rep(counts, widths))
stopifnot(length(z) == n, sum(z) == sum(counts))
set.seed(63)
y <- as.numeric(3L - sample.int(5, n, replace = TRUE))

# Use the same sampler for sums and labels. The default batch has at
# most one million doubles. Discard each batch before requesting the next.
sampler <- if (npairs > 0) { "cpp_pairs" } else { "cpp" }
strata <- if (design == "complete") { NULL } else { block }
sums <- NULL
observed <- hits <- ties <- p <- native <- NA_real_
set.seed(seed)
time <- system.time({
  if (task == "assignments") {
    if (design == "complete") {
      draw <- complete_randomization_batches(n, sum(z), B, sampler = sampler)
    } else {
      draw <- blocked_randomization_batches(z, block, B, sampler = sampler)
    }
    left <- B
    while (left > 0) {
      left <- left - ncol(draw())
    }
  } else if (task == "sums") {
    sums <- sample_rank_sums(y, z, B, strata, sampler)
  } else if (method == "libcoin") {
    fit <- LinStatExpCov(matrix(z), matrix(y), block = block, nresample = B)
    observed <- fit$LinearStatistic
    sums <- as.numeric(fit$PermutedLinearStatistic)
    native <- doTest(fit, teststat = "scalar", alternative = "greater")$p.value
    p <- (1 + B * native) / (1 + B)
  } else {
    observed <- sum(z * y)
    sums <- as.numeric(sample_rank_sums(y, z, B, strata, sampler))
    p <- (1 + sum(sums >= observed)) / (1 + B)
  }
})
state <- .Random.seed
if (task == "assignments") {
  stopifnot(left == 0, is.null(draw()))
} else {
  sums <- as.numeric(sums)
  if (task == "sums") {
    observed <- sum(z * y)
  }
  ties <- sum(sums == observed)
  hits <- sum(sums > observed) + ties
  stopifnot(length(sums) == B, observed == sum(y[z == 1]),
            all(is.finite(sums)), all(sums == trunc(sums)))
  if (task == "test") {
    stopifnot(abs(p - (1 + hits) / (1 + B)) < 1e-14)
  }
  if (method == "libcoin") {
    stopifnot(abs(native - hits / B) < 1e-14)
  }
}
saveRDS(list(sums, state), paste0(out, ".rds"), compress = FALSE, version = 2)
saveRDS(state, paste0(out, ".rng"), compress = FALSE, version = 2)
row <- data.frame(n, design, B, seed, task, method, elapsed = time[["elapsed"]],
                  observed, hits, ties, p, native)
write.csv(row, paste0(out, ".csv"), row.names = FALSE)
