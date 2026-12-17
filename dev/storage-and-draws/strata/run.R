# Time the full test, rotating methods within each design and seed.
library(fastRI)
library(libcoin)
stopifnot(normalizePath(find.package("fastRI")) ==
          normalizePath(file.path("private", "fastRI")))
source("study.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
cases <- designs()
methods <- c("rule", "direct", "current", "fair", "libcoin", "eighths")
fingerprint <- function(x) {
  file <- tempfile()
  on.exit(unlink(file))
  saveRDS(x, file, compress = FALSE, version = 2)
  unname(tools::md5sum(file))
}


measure <- function(id, B, seed, method, position) {
  a <- cases[[id]]
  sizes <- as.numeric(table(a$block))
  counts <- as.numeric(tapply(a$z, a$block, sum))
  fixed <- length(unique(sizes)) == 1
  y <- a$y
  z <- a$z
  block <- a$block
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
  data.frame(id, units = length(z), strata = length(sizes), treated = sum(z),
             width = if (fixed) { sizes[1] } else { NA },
             count = if (fixed) { counts[1] } else { NA },
             B, seed, method, position, elapsed = unname(delta["elapsed"]),
             cpu = sum(delta[c("user.self", "sys.self")]),
             observed = obs, ties = result$ties, hits, p = result$p,
             rng = fingerprint(state), hash = fingerprint(s),
             first = fingerprint(head(s, 1000)))
}

stopifnot(!file.exists("times.csv"))
for (method in methods) {
  invisible(measure("interior", 1000, 777, method, 0))
}
for (j in seq_along(cases)) {
  id <- names(cases)[j]
  rows <- list()
  for (seed in 901:903) {
    sizes <- if ((seed + j) %% 2 == 0) { c(1000, 10000) } else { c(10000, 1000) }
    for (B in sizes) {
      # Each method occupies each position once over the six calls
      # per design. Exclude cleanup between groups of six.
      invisible(gc())
      offset <- (j - 1L + seed - 901L + 3L * (B == 10000)) %% 6L
      for (position in 1:6) {
        method <- methods[1L + (offset + position - 1L) %% 6L]
        rows[[length(rows) + 1L]] <- measure(id, B, seed, method, position)
      }
    }
  }
  d <- do.call(rbind, rows)
  write.table(d, "times.csv", sep = ",", row.names = FALSE,
              col.names = j == 1, append = j > 1)
  cat(format(Sys.time()), "completed", j, "of", length(cases), id, "\n")
}

# In each mixed case, compare every sum for seed 901 with the labels
# from the new rule and verify the full sequence of stratum counts.
d <- read.csv("times.csv")
for (case in c("previous", "interior", "boundary")) {
  a <- cases[[case]]
  expected <- subset(d, id == case & B == 10000 & seed == 901 & method == "rule")
  counts <- as.numeric(tapply(a$z, a$block, sum))
  set.seed(901)
  draw <- blocked_randomization_batches(a$z, a$block, 10000, 100, sampler = "cpp_rule")
  check <- numeric(10000)
  for (i in seq(1L, 10000L, by = 100L)) {
    x <- draw()
    stopifnot(all(x == 0 | x == 1), all(rowsum(x, a$block) == counts))
    check[i:(i + 99)] <- drop(crossprod(x, a$y))
  }
  stopifnot(is.null(draw()), nrow(expected) == 1,
            fingerprint(check) == expected$hash,
            fingerprint(.GlobalEnv$.Random.seed) == expected$rng)
  cat("verified", case, "\n")
}
cat("finished\n")
