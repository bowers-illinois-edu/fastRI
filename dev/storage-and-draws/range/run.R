# One process handles all four methods to alternate them within each
# combination of design, seed and draw count. Use one numerical thread.
library(fastRI)
library(libcoin)
stopifnot(normalizePath(find.package("fastRI")) ==
          normalizePath(file.path("private", "fastRI")))
source("trial.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
n <- 10000L
set.seed(63)
y <- as.numeric(3L - sample.int(5, n, replace = TRUE))
block <- factor(rep(1, n))
methods <- c("direct", "fair", "eighths", "libcoin")

fingerprint <- function(x) {
  file <- tempfile()
  on.exit(unlink(file))
  saveRDS(x, file, compress = FALSE, version = 2)
  unname(tools::md5sum(file))
}

measure <- function(m, B, seed, method, position) {
  z <- as.numeric(seq_len(n) <= m)
  invisible(gc())
  set.seed(seed)
  start <- proc.time()
  result <- trial(method, y, z, block, B)
  delta <- proc.time() - start
  state <- .GlobalEnv$.Random.seed
  s <- result$sums
  obs <- sum(y[z == 1])
  hits <- sum(s > obs) + sum(s == obs)
  stopifnot(length(s) == B, all(is.finite(s)), all(s == trunc(s)),
            result$observed == obs, result$ties == sum(s == obs),
            abs(result$p - (1 + hits) / (B + 1)) < 1e-14)
  data.frame(treated = m, B, seed, method, position,
             elapsed = unname(delta["elapsed"]),
             cpu = sum(delta[c("user.self", "sys.self")]),
             observed = obs, ties = result$ties, hits, p = result$p,
             rng = fingerprint(state), hash = fingerprint(s),
             first = fingerprint(head(s, 1000)))
}

stopifnot(!file.exists("times.csv"))
# Warm up all calls before the first timed comparison.
for (method in methods) {
  invisible(measure(4000, 1000, 777, method, 0))
}
# Start with the previous comparison. Spread neighboring allocations
# across the run. Alternate the smaller arm and vary order by seed.
percents <- c(40, 37, 45, 30, 43, 33, 38, 42, 35, 31, 44, 39, 34, 41, 36, 32)
targets <- as.vector(rbind(percents, 100 - percents)) * 100
first <- TRUE
for (j in seq_along(targets)) {
  m <- targets[j]
  for (seed in 901:903) {
    sizes <- if ((seed + j) %% 2 == 0) { c(1000, 10000) } else { c(10000, 1000) }
    for (B in sizes) {
      offset <- (j - 1L + seed - 901L + 2L * (B == 10000)) %% 4L
      for (position in 1:4) {
        method <- methods[1L + (offset + position - 1L) %% 4L]
        row <- measure(m, B, seed, method, position)
        write.table(row, "times.csv", sep = ",", row.names = FALSE,
                    col.names = first, append = !first)
        first <- FALSE
      }
    }
  }
  cat(format(Sys.time()), "completed", j, "of", length(targets), "treated", m, "\n")
}
# Only the fair start lacks a 40/60 reference in the preceding study.
# Recover all 10,000 labels per draw in small batches for seed 901.
d <- read.csv("times.csv")
for (m in c(4000L, 6000L)) {
  baseline <- subset(d, treated == m & seed == 901 & B == 10000 & method == "fair")
  set.seed(901)
  labels <- complete_randomization_batches(n, m, 10000, sampler = "cpp")
  check <- numeric(10000)
  for (i in seq(1L, 10000L, by = 100L)) {
    a <- labels()
    stopifnot(all(a == 0 | a == 1), all(colSums(a) == m))
    check[i:(i + 99)] <- drop(crossprod(a, y))
  }
  stopifnot(is.null(labels()), nrow(baseline) == 1,
            fingerprint(check) == baseline$hash,
            fingerprint(.GlobalEnv$.Random.seed) == baseline$rng)
  cat("verified fair", m, "\n")
}
cat("finished\n")
