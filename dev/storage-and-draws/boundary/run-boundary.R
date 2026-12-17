library(fastRI)
stopifnot(normalizePath(find.package("fastRI")) ==
            normalizePath(file.path("private", "fastRI")))
source("boundary.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
B <- 10000L
fingerprint <- function(x) {
  path <- tempfile()
  on.exit(unlink(path))
  saveRDS(x, path, compress = FALSE, version = 2)
  unname(tools::md5sum(path))
}

measure <- function(n, m, task, method, seed, position) {
  set.seed(seed)
  start <- proc.time()
  result <- request(n, m, method, task, B)
  dt <- proc.time() - start
  rng <- fingerprint(.GlobalEnv$.Random.seed)
  # Check the label counts and reconstruct every sum outside the timer.
  # Only a single 100-column batch enters each matrix product.
  if (task == "labels") {
    scores <- score_matrix(n)
    sums <- do.call(rbind, lapply(result, function(z) {
      stopifnot(all(z == 0L | z == 1L), all(colSums(z) == m))
      crossprod(z, scores)
    }))
  } else {
    sums <- result
  }
  stopifnot(nrow(sums) == B)
  data.frame(n, m, task, method, seed, position, B,
             elapsed = unname(dt["elapsed"]), cpu = sum(dt[c("user.self", "sys.self")]),
             rng, hash = fingerprint(result), first = fingerprint(sums[, 1]),
             joint = if (task == "one") { NA_character_ } else { fingerprint(sums) })
}

# Rotate the order of starts for each task across seeds. Mix the
# three sizes independently of the order of treated counts.
stopifnot(!file.exists("results.csv"))
for (method in starts) {
  for (task in tasks) {
    invisible(request(1024, 410, method, task, 12))
  }
}
set.seed(916)
cases <- expand.grid(n = 1023:1025, m = targets)
cases <- cases[sample.int(nrow(cases)), ]
rotate <- function(x, offset) {
  x[1 + (seq_along(x) - 1 + offset) %% length(x)]
}
for (i in seq_len(nrow(cases))) {
  n <- cases$n[i]
  m <- cases$m[i]
  rows <- list()
  for (seed in 901:903) {
    for (task in rotate(tasks, i + seed)) {
      position <- 0
      for (method in rotate(starts, i + seed + match(task, tasks))) {
        position <- position + 1
        invisible(gc())
        rows[[length(rows) + 1]] <- measure(n, m, task, method, seed, position)
      }
    }
  }
  x <- do.call(rbind, rows)
  for (g in split(x, list(x$seed, x$method))) {
    stopifnot(nrow(g) == 3, length(unique(g$rng)) == 1,
              length(unique(g$first)) == 1, g$joint[g$task == "labels"] ==
                g$joint[g$task == "three"])
  }
  write.table(x, "results.csv", sep = ",", row.names = FALSE,
              col.names = i == 1, append = i != 1)
  cat(i, n, m, "verified\n")
}
invisible(times(read.csv("results.csv")))
cat("finished\n")
