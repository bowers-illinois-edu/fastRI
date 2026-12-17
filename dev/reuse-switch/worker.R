# Keep the same statistic, outcome generator and batch width as in
# dev/sparse-sampling/worker.R. Replays take place after both timings.
make_study <- function(n, m) {
  set.seed(63)
  list(n = n, m = m, z = as.integer(seq_len(n) <= m),
       score = 2 * rank(sample.int(11, n, replace = TRUE)))
}

generator <- function(a, B) {
  complete_randomization_batches(a$n, a$m, B, 100, "integer", "cpp_smaller")
}

measure <- function(a, B, task) {
  if (task == "test") {
    obs <- sum(a$score[a$z == 1])
    sums <- sample_rank_sums(a$score, a$z, B, sampler = "cpp_smaller")[, 1]
    hits <- sum(sums >= obs)
    return(list(draws = length(sums), sums = sums, hits = hits,
                ties = sum(sums == obs), p = (1 + hits) / (1 + B)))
  }
  stopifnot(task == "labels")
  get_batch <- generator(a, B)
  draws <- 0L
  repeat {
    labels <- get_batch()
    if (is.null(labels)) { break }
    draws <- draws + ncol(labels)
  }
  list(draws = draws, hits = NA_integer_, ties = NA_integer_, p = NA_real_)
}

fingerprint <- function(x) {
  digest::digest(x, algo = "sha256", serializeVersion = 2)
}

verify <- function(a, B) {
  get_batch <- generator(a, B)
  hashes <- character(ceiling(B / 100))
  sums <- numeric(B)
  draws <- 0L
  for (j in seq_along(hashes)) {
    z <- get_batch()
    stopifnot(is.integer(z), nrow(z) == a$n, all(colSums(z) == a$m),
              min(z) == 0L, max(z) == 1L)
    hashes[j] <- digest::digest(z, algo = "xxhash64", serializeVersion = 2)
    sums[draws + seq_len(ncol(z))] <- crossprod(a$score, z)
    draws <- draws + ncol(z)
  }
  stopifnot(draws == B, is.null(get_batch()))
  list(draws = draws, sums = sums, labels = fingerprint(hashes))
}

# Timing and replay share a worker, so collect garbage outside each
# timed interval. Never run the two builds concurrently.
time_task <- function(a, B, task, seed, reps) {
  set.seed(seed)
  invisible(measure(a, min(B, 100L), task))
  invisible(gc(FALSE))
  seconds <- numeric(reps)
  for (i in seq_len(reps)) {
    set.seed(seed)
    start <- Sys.time()
    result <- measure(a, B, task)
    seconds[i] <- as.numeric(difftime(Sys.time(), start, units = "secs"))
  }
  list(result = result, state = .Random.seed, elapsed = mean(seconds))
}

run_case <- function(n, m, B, seed, position, task_order) {
  a <- make_study(n, m)
  # Repeat very short timings with the same seed. They contribute one
  # independent timing pair per seed to the comparison.
  reps <- max(1L, ceiling(60000 / B / max(1, n / 100)))
  trials <- lapply(task_order, function(task) { time_task(a, B, task, seed, reps) })
  set.seed(seed)
  replay <- verify(a, B)
  after <- .Random.seed
  true_obs <- as.numeric(crossprod(a$score, a$z))
  do.call(rbind, lapply(seq_along(task_order), function(i) {
    task <- task_order[i]
    timed <- trials[[i]]
    ans <- timed$result
    stopifnot(ans$draws == B, identical(timed$state, after))
    if (task == "test") {
      hits <- sum(replay$sums >= true_obs)
      stopifnot(identical(ans$sums, replay$sums), ans$hits == hits,
                ans$ties == sum(replay$sums == true_obs),
                ans$p == (hits + 1) / (B + 1))
    }
    data.frame(n, m, B, seed, task, position, reps, elapsed = timed$elapsed,
               draws = ans$draws, verified = replay$draws,
               labels = replay$labels, sums = fingerprint(replay$sums),
               rng = fingerprint(timed$state), replay_rng = fingerprint(after),
               hits = ans$hits, ties = ans$ties, p = ans$p)
  }))
}
