# Start fresh R sessions each round. Only one worker runs at a time.
library(parallel)
source("worker.R")
source("designs.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

load_build <- function(root, build) {
  setwd(root)
  lib <- normalizePath(file.path("..", build))
  .libPaths(c(lib, .libPaths()))
  library(fastRI)
  dll <- normalizePath(getLoadedDLLs()[["fastRI"]][["path"]])
  stopifnot(startsWith(dll, paste0(lib, "/fastRI/")))
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  source("worker.R", local = .GlobalEnv)
  invisible(measure(make_study(list(widths = 2500L, counts = 75L)), 100L))
  digest::digest(file = dll, algo = "sha256")
}

timed <- function(a, B, seed, reps) {
  set.seed(seed)
  invisible(measure(a, 100L))
  invisible(gc(FALSE))
  seconds <- numeric(reps)
  for (i in seq_len(reps)) {
    set.seed(seed)
    start <- Sys.time()
    ans <- measure(a, B)
    seconds[i] <- as.numeric(difftime(Sys.time(), start, units = "secs"))
    # Repeating a seed must reproduce every draw. Do not count
    # repetitions as additional independent seeds.
    if (i == 1L) {
      first <- ans
      state <- .Random.seed
    } else {
      stopifnot(identical(ans, first), identical(state, .Random.seed))
    }
  }
  list(answer = ans, state = state, elapsed = mean(seconds))
}

check_pair <- function(pair, a, d, round, B, seed, reps, builds, hashes) {
  # Rebuild the full list in R for every draw. This reference runs
  # after both timed calls and requires no assignment matrix.
  set.seed(seed)
  expected <- numeric(B)
  for (j in seq_len(B)) {
    expected[j] <- sum(a$score[sample.int(d$n, d$m)])
  }
  after <- .Random.seed
  observed <- sum(a$score[seq_len(d$m)])
  hits <- sum(expected >= observed)
  ties <- sum(expected == observed)
  rows <- lapply(1:2, function(pos) {
    trial <- pair[[pos]]
    ans <- trial$answer
    stopifnot(identical(ans$sums, expected), identical(trial$state, after),
              ans$hits == hits, ans$ties == ties, ans$p == (hits + 1) / (B + 1))
    data.frame(d, round, B, seed, build = builds[pos], binary = hashes[pos],
               position = pos, reps, elapsed = trial$elapsed, verified = length(expected),
               sums = hash(ans$sums), reference_sums = hash(expected),
               rng = hash(trial$state), reference_rng = hash(after),
               hits = ans$hits, ties = ans$ties, reference_hits = hits,
               reference_ties = ties, hexadecimal = sprintf("%a", ans$p))
  })
  do.call(rbind, rows)
}

run_round <- function(round) {
  B <- if (round == 1L) { 1000L } else { 10000L }
  builds <- c("two", "four")
  workers <- makePSOCKcluster(2L, outfile = "workers.log", rscript_args = "--vanilla")
  on.exit(stopCluster(workers))
  hashes <- vapply(1:2, function(i) {
    clusterCall(workers[i], load_build, getwd(), builds[i])[[1]]
  }, character(1))
  stopifnot(!anyDuplicated(hashes))
  d <- designs()
  set.seed(1800 + round)
  d <- d[sample.int(nrow(d)), ]
  # Save complete pairs. On a restart verify the original timing
  # order, seeds and installed binaries before skipping any pair.
  file <- "results.csv"
  done <- 0L
  if (file.exists(file)) {
    old <- read.csv(file)
    stopifnot(nrow(old) %% 2 == 0, all(old$binary == hashes[match(old$build, builds)]))
    done <- nrow(old) / 2
  }
  index <- (round - 1L) * nrow(d) * 4L
  for (j in seq_len(nrow(d))) {
    study <- d[j, ]
    a <- make_study(list(widths = study$n, counts = study$m))
    # Reduce clock noise by timing at least 1.2 million selections.
    reps <- max(1L, ceiling(1200000 / (B * study$m)))
    for (s in 1:4) {
      seed <- 960L + 4L * (round - 1L) + s
      order <- if ((s + j + round) %% 2 == 0) { 1:2 } else { 2:1 }
      index <- index + 1L
      if (index <= done) {
        prev <- old[2L * index - 1:0, ]
        stopifnot(all(prev$n == study$n & prev$m == study$m & prev$seed == seed &
                      prev$round == round & prev$B == B & prev$build == builds[order]))
        next
      }
      pair <- lapply(order, function(i) {
        clusterCall(workers[i], timed, a, B, seed, reps)[[1]]
      })
      rows <- check_pair(pair, a, study, round, B, seed, reps, builds[order], hashes[order])
      write.table(rows, file, append = index > 1, col.names = index == 1,
                  row.names = FALSE, sep = ",")
    }
    cat(format(Sys.time()), "round", round, j, "of", nrow(d), study$n, study$m, "\n")
    flush.console()
  }
}

stopifnot(any(readLines("check.log") == "finished build tests"))
for (round in 1:3) {
  run_round(round)
}
source("test-results.R")
cat("finished\n")
