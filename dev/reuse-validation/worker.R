make_study <- function(layout) {
  widths <- layout$widths
  counts <- layout$counts
  n <- sum(widths)
  block <- rep(seq_along(widths), widths)
  z <- as.integer(sequence(widths) <= counts[block])
  if (length(widths) > 1) {
    # Interleave units to require correct original-row indexing.
    idx <- order(sequence(widths))
    block <- block[idx]
    z <- z[idx]
  } else {
    block <- NULL
  }
  set.seed(63)
  list(z = z, block = block, counts = counts,
       score = 2 * rank(sample.int(11, n, replace = TRUE)))
}

measure <- function(a, B) {
  obs <- sum(a$score[a$z == 1])
  sums <- sample_rank_sums(a$score, a$z, B, a$block, "cpp_smaller")[, 1]
  hits <- sum(sums >= obs)
  list(sums = sums, hits = hits, ties = sum(sums == obs), p = (hits + 1) / (B + 1))
}

hash <- function(x, algo = "sha256") {
  digest::digest(x, algo = algo, serializeVersion = 2)
}

verify <- function(a, B) {
  next_batch <- if (is.null(a$block)) {
    complete_randomization_batches(length(a$z), a$counts, B, 100, "integer", "cpp_smaller")
  } else {
    blocked_randomization_batches(a$z, a$block, B, 100, "integer", "cpp_smaller")
  }
  hashes <- character(ceiling(B / 100))
  sums <- numeric(B)
  draws <- 0L
  for (j in seq_along(hashes)) {
    z <- next_batch()
    stopifnot(is.integer(z), nrow(z) == length(a$z), min(z) == 0L, max(z) == 1L)
    counts <- if (is.null(a$block)) { colSums(z) } else { rowsum(z, a$block) }
    stopifnot(all(counts == a$counts))
    hashes[j] <- hash(z, "xxhash64")
    sums[draws + seq_len(ncol(z))] <- crossprod(a$score, z)
    draws <- draws + ncol(z)
  }
  stopifnot(draws == B, is.null(next_batch()))
  list(sums = sums, labels = hash(hashes))
}

run_case <- function(id, layout, B, seed, position) {
  a <- make_study(layout)
  # Amortize very short timings. Each seed still counts only once.
  reps <- max(1L, ceiling(20000000 / (B * as.double(length(a$z)))))
  set.seed(seed)
  invisible(measure(a, min(B, 100L)))
  invisible(gc(FALSE))
  seconds <- numeric(reps)
  for (i in seq_len(reps)) {
    set.seed(seed)
    start <- Sys.time()
    ans <- measure(a, B)
    seconds[i] <- as.numeric(difftime(Sys.time(), start, units = "secs"))
  }
  after <- .Random.seed
  set.seed(seed)
  replay <- verify(a, B)
  state <- .Random.seed
  obs <- as.numeric(crossprod(a$score, a$z))
  hits <- sum(replay$sums >= obs)
  stopifnot(identical(ans$sums, replay$sums), identical(after, state),
            ans$hits == hits, ans$ties == sum(replay$sums == obs),
            ans$p == (1 + hits) / (1 + B))
  data.frame(id, B, seed, position, reps, elapsed = mean(seconds),
             verified = length(replay$sums), labels = replay$labels,
             sums = hash(ans$sums), rng = hash(after), replay_rng = hash(state),
             hits, ties = ans$ties, p = ans$p, hexadecimal = sprintf("%a", ans$p))
}
