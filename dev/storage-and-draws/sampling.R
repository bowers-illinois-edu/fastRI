# One R process per design and task. The parent measures process peak
# memory including both draw counts and three seeds. For each timing we
# construct a fresh generator or compute a fresh test through the p-value.
library(fastRI)
library(libcoin)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
args <- commandArgs(TRUE)
m <- as.integer(args[1])
task <- args[2]
out <- args[3]
mixed <- m == 5280L
n <- 10000L
if (mixed) {
  widths <- rep(c(2, 57, 61, 100, 80, 100, 100), 20)
  counts <- rep(c(1, 26, 33, 45, 64, 55, 40), 20)
  block <- factor(rep(seq_along(widths), widths))
  z <- as.numeric(sequence(widths) <= rep(counts, widths))
} else {
  block <- NULL
  z <- as.numeric(seq_len(n) <= m)
}
stopifnot(sum(z) == m, length(z) == n)
coin_block <- if (mixed) { block } else { factor(rep(1, n)) }
set.seed(63)
y <- as.numeric(3L - sample.int(5, n, replace = TRUE))
labels <- task %in% c("R", "cpp_auto", "cpp_smaller")
stopifnot(labels || task %in% c("auto_test", "libcoin_test", "auto_sums"))

# As in dev/smaller-group/timing/worker.R, discard each label matrix.
# Outside the timing, replay one seed for each method to check the
# labeled draws. Compare their sums with the direct test for cpp_auto.
draw_batches <- function(B, method, verify = FALSE) {
  draw <- if (mixed) {
    blocked_randomization_batches(z, block, B, sampler = method)
  } else {
    complete_randomization_batches(n, m, B, sampler = method)
  }
  if (verify) {
    check <- numeric(B)
  }
  done <- 0L
  while (done < B) {
    batch <- draw()
    k <- ncol(batch)
    if (verify) {
      stopifnot(nrow(batch) == n, k == min(100, B - done),
                all(batch == 0 | batch == 1), all(colSums(batch) == m))
      if (mixed) {
        stopifnot(all(rowsum(batch, block) == counts))
      }
      check[done + seq_len(k)] <- drop(crossprod(batch, y))
    }
    done <- done + k
    batch <- NULL
  }
  stopifnot(done == B, is.null(draw()))
  if (verify) {
    return(check)
  }
  invisible(NULL)
}

run_trial <- function(B, seed) {
  invisible(gc())
  set.seed(seed)
  observed <- p <- ties <- NA_real_
  start <- proc.time()
  if (labels) {
    draw_batches(B, task)
  } else if (task == "auto_sums") {
    sums <- sample_rank_sums(y, z, B, block, "cpp_auto")
  } else if (task == "auto_test") {
    observed <- sum(z * y)
    sums <- as.numeric(sample_rank_sums(y, z, B, block, "cpp_auto"))
    p <- (1 + sum(sums >= observed)) / (B + 1)
  } else {
    # Use the individual-row method timed in the previous comparisons.
    fit <- LinStatExpCov(matrix(z), matrix(y), block = coin_block, nresample = B)
    observed <- as.numeric(fit$LinearStatistic)
    sums <- as.numeric(fit$PermutedLinearStatistic)
    raw <- doTest(fit, teststat = "scalar", alternative = "greater")$p.value
    p <- (1 + B * raw) / (B + 1)
  }
  delta <- proc.time() - start
  state <- .GlobalEnv$.Random.seed
  if (task == "auto_sums") {
    sums <- as.numeric(sums)
    stopifnot(length(sums) == B, all(is.finite(sums)), all(sums == trunc(sums)))
  } else if (!labels) {
    ties <- sum(sums == observed)
    stopifnot(observed == sum(y[z == 1]), length(sums) == B,
              all(is.finite(sums)), all(sums == trunc(sums)),
              abs(p - (1 + ties + sum(sums > observed)) / (B + 1)) < 1e-14)
  }
  # The hashes let us check the ordered sums and final RNG states across
  # machines without retaining a matrix of 100 million treatment labels.
  file <- tempfile()
  saveRDS(state, file, compress = FALSE, version = 2)
  rng <- unname(tools::md5sum(file))
  hash <- NA_character_
  if (!labels) {
    saveRDS(sums, file, compress = FALSE, version = 2)
    hash <- unname(tools::md5sum(file))
  }
  data.frame(treated = m, task, B, seed, elapsed = unname(delta["elapsed"]),
             cpu = sum(delta[c("user.self", "sys.self")]), observed, ties,
             p, rng, hash)
}

if (length(args) == 4L && args[4] == "verify") {
  stopifnot(labels || task == "auto_sums")
  d <- read.csv(out)
  set.seed(901)
  method <- if (labels) { task } else { "cpp_auto" }
  check <- draw_batches(10000, method, TRUE)
  file <- tempfile()
  saveRDS(.GlobalEnv$.Random.seed, file, compress = FALSE, version = 2)
  stopifnot(unname(tools::md5sum(file)) == d$rng[d$seed == 901 & d$B == 10000])
  if (task == "auto_sums") {
    # Compare sums reconstructed from all 10,000 label columns with
    # the timed sums. summarize.R also checks every seed against auto_test.
    saveRDS(check, file, compress = FALSE, version = 2)
    stopifnot(unname(tools::md5sum(file)) == d$hash[d$seed == 901 & d$B == 10000])
  }
  if (task == "cpp_auto") {
    set.seed(901)
    stopifnot(identical(check, as.numeric(sample_rank_sums(y, z, 10000, block, task))))
  }
  quit(save = "no")
}

# Warm the function before comparing elapsed times for complete calls.
invisible(run_trial(5L, 777L))
rows <- list()
for (seed in 901:903) {
  sizes <- if (seed == 902) { c(10000L, 1000L) } else { c(1000L, 10000L) }
  for (B in sizes) {
    rows[[length(rows) + 1L]] <- run_trial(B, seed)
  }
}
write.csv(do.call(rbind, rows), out, row.names = FALSE)
