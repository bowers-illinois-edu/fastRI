# Rscript --vanilla worker.R <mode> <design> <build> <B> <seed> <task> <file>
args <- commandArgs(TRUE)
mode <- args[1]
design <- args[2]
build <- args[3]
B <- as.integer(args[4])
seed <- as.integer(args[5])
task <- args[6]
path <- args[7]
library(fastRI)
stopifnot(normalizePath(find.package("fastRI")) ==
            normalizePath(file.path("..", build, "fastRI")))
RNGkind("Mersenne-Twister", "Inversion", "Rejection")

if (design == "mixed") {
  sizes <- c(2, 4000, 4000, 10000, 820, 2048, 58, 56, 3, 4)
  treated <- c(1, 100, 101, 2, 816, 5, 29, 11, 3, 0)
  block <- rep(seq_along(sizes), sizes)[order(sequence(sizes))]
  z <- as.integer(ave(seq_along(block), block, FUN = seq_along) <= treated[block])
} else {
  layout <- as.integer(strsplit(design, "_", fixed = TRUE)[[1]])
  sizes <- layout[1]
  treated <- layout[2]
  block <- NULL
  z <- as.integer(seq_len(sizes) <= treated)
}
n <- length(z)
which_block <- if (is.null(block)) { rep(1, n) } else { block }
layout <- paste(paste(rowsum(matrix(z), which_block)[, 1], tabulate(which_block), sep = "/"),
                collapse = " ")
host <- Sys.getenv("FASTRI_HOST")
stopifnot(host %in% c("laptop", "koelsch"))
stopifnot(sum(z) == sum(treated))
# Use a fixed, tied outcome vector across samplers and both draw counts.
set.seed(63)
score <- 2 * rank(sample.int(11, n, replace = TRUE))

generator <- function(size, batch) {
  if (is.null(block)) {
    return(complete_randomization_batches(n, treated, size, batch, "integer", "cpp_smaller"))
  }
  blocked_randomization_batches(z, block, size, batch, "integer", "cpp_smaller")
}

measure <- function(size) {
  if (task == "test") {
    observed <- sum(score[z == 1])
    sums <- sample_rank_sums(score, z, size, block, "cpp_smaller")[, 1]
    hits <- sum(sums >= observed)
    return(list(draws = length(sums), sums = sums, hits = hits,
                ties = sum(sums == observed), p = (1 + hits) / (1 + size)))
  }
  next_batch <- generator(size, 100)
  draws <- 0L
  repeat {
    labels <- next_batch()
    if (is.null(labels)) { break }
    draws <- draws + ncol(labels)
  }
  list(draws = draws, hits = NA_integer_, ties = NA_integer_, p = NA_real_)
}

library_hash <- function() {
  digest::digest(file = getLoadedDLLs()[["fastRI"]][["path"]], algo = "sha256")
}

if (mode == "measure") {
  # Repeat very short calls. Restore the seed before each timed call.
  # Repetitions improve timing precision but add no independent draws.
  reps <- max(2, ceiling(100000 / B / max(1, n / 250)))
  for (i in 1:3) { invisible(measure(min(B, 200L))) }
  invisible(gc())
  times <- numeric(reps)
  cpu <- proc.time()
  for (i in seq_len(reps)) {
    set.seed(seed)
    start <- Sys.time()
    result <- measure(B)
    times[i] <- as.numeric(difftime(Sys.time(), start, units = "secs"))
  }
  seconds <- sum((proc.time() - cpu)[1:2]) / reps
  saveRDS(list(result = result, after = .Random.seed, elapsed = mean(times),
               cpu = seconds, reps = reps, library_hash = library_hash()), path)
} else {
  stopifnot(mode == "verify")
  # Replay outside the timed process so the label matrix cannot
  # inflate peak memory for a test computing only treated sums.
  saved <- readRDS(path)
  ans <- saved$result
  stopifnot(ans$draws == B, identical(saved$library_hash, library_hash()))
  hash <- function(x) { digest::digest(x, algo = "sha256", serializeVersion = 2) }
  set.seed(seed)
  next_batch <- generator(B, 100L)
  hashes <- character(B / 100L)
  expected <- numeric(B)
  for (j in seq_along(hashes)) {
    labels <- next_batch()
    stopifnot(is.integer(labels), nrow(labels) == n, ncol(labels) == 100L,
              min(labels) == 0L, max(labels) == 1L)
    if (is.null(block)) {
      stopifnot(all(colSums(labels) == treated))
    } else {
      stopifnot(all(rowsum(labels, block) == treated))
    }
    # A fixed batch width makes this digest comparable for both tasks.
    hashes[j] <- hash(labels)
    expected[(j - 1L) * 100L + 1:100] <- crossprod(score, labels)
  }
  stopifnot(is.null(next_batch()), identical(saved$after, .Random.seed))
  if (task == "test") {
    observed <- as.numeric(crossprod(score, z))
    hits <- sum(expected >= observed)
    stopifnot(identical(ans$sums, expected), hits == ans$hits,
              ans$ties == sum(expected == observed), ans$p == (hits + 1) / (B + 1))
  }
  row <- data.frame(host, layout, library_hash = saved$library_hash, design, build, task, B, seed, reps = saved$reps,
                    elapsed = saved$elapsed, cpu = saved$cpu, draws = ans$draws,
                    verified = length(expected), hits = ans$hits, ties = ans$ties, p = ans$p,
                    rng = hash(saved$after), replay_rng = hash(.Random.seed),
                    label_hash = hash(hashes))
  write.csv(row, paste0(path, ".csv"), row.names = FALSE)
}
