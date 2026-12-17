# This experiment needs the private version of fastRI from ../strata.
# In that build only, cpp_pairs forces 3/8 and cpp forces 1/2.
if (file.exists("analysis-range.R")) {
  source("study.R")
  source("analysis-range.R")
} else {
  # Recreate the report directly from the archived timings.
  source("../strata/study.R")
  source("../range/analysis.R")
}
targets <- c(320L, 330L, 410L, 440L, 451L)
starts <- c("direct", "eighths", "fair")
tasks <- c("labels", "one", "three")
keys <- c("n", "m", "task", "method", "seed")

# R's RNG.c, rbits() and R_unif_index() with Rejection sampling.
# The loop includes the upper endpoint even for a multiple of 16.
uniforms <- function(choices) {
  bits <- ceiling(log2(choices))
  (1 + floor(bits / 16)) * 2^bits / choices
}

# Count both the requests to R and the underlying calls to unif_rand.
# cost() integrates over the binomial count of initial marks.
work <- function(n, m, method) {
  x <- cost(n, m, method)
  draws <- if (method == "direct") {
    sum(uniforms(n - seq_len(min(m, n - m)) + 1))
  } else {
    2 * x$initial + x$attempts * uniforms(n)
  }
  data.frame(calls = x$total, uniforms = draws, proposals = x$attempts)
}

score_matrix <- function(n) {
  i <- seq_len(n)
  cbind(tied = (i %% 5) - 2, rank = i, last = as.numeric(i == n))
}

request <- function(n, m, method, task, B, batch = 100L) {
  sampler <- samplers[[method]]
  if (task == "labels") {
    # All methods write consecutive rows. The blocked wrapper would
    # otherwise use an extra row index only for the private cpp_pairs.
    draw <- fastRI:::compiled_batches(NULL, n, m, B, batch, "integer", sampler)
    return(lapply(seq_len(ceiling(B / batch)), function(j) { draw() }))
  }
  scores <- score_matrix(n)
  if (task == "one") {
    scores <- scores[, 1, drop = FALSE]
  }
  sample_rank_sums(scores, as.integer(seq_len(n) <= m), B, sampler = sampler)
}

ordered_results <- function(x) {
  grid <- expand.grid(n = 1023:1025, m = targets, task = tasks,
                      method = starts, seed = 901:903, stringsAsFactors = FALSE)
  sort_rows <- function(d) {
    d[do.call(order, unname(as.list(d[keys]))), , drop = FALSE]
  }
  x <- sort_rows(x)
  grid <- sort_rows(grid)
  stopifnot(nrow(x) == nrow(grid), all(is.finite(x$elapsed)), all(x$elapsed > 0))
  for (key in keys) {
    stopifnot(all(x[[key]] == grid[[key]]))
  }
  x
}

times <- function(x) {
  x <- ordered_results(x)
  med <- aggregate(elapsed ~ n + m + task + method, x, median)
  d <- reshape(med, idvar = c("n", "m", "task"), timevar = "method",
               direction = "wide")
  names(d) <- sub("^elapsed[.]", "", names(d))
  best <- pmin(d$direct, d$eighths, d$fair)
  chosen <- ifelse(100 * d$m < 32 * d$n, "direct",
                   ifelse(100 * d$m <= 43 * d$n, "eighths", "fair"))
  d$choice <- chosen
  d$ratio <- as.matrix(d[starts])[cbind(seq_len(nrow(d)), match(chosen, starts))] / best
  d[order(d$task, d$m, d$n), ]
}

agree <- function(x, y) {
  a <- ordered_results(x)
  b <- ordered_results(y)
  for (key in c("hash", "rng")) {
    stopifnot(!anyNA(a[[key]]), identical(a[[key]], b[[key]]))
  }
  TRUE
}
