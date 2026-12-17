# These expectations concern the forced sampling methods, not the
# public choice for small blocks. A call returns a uniform integer.
# Different ranges of integers need not cost the same time.
cost <- function(n, m, method) {
  target <- min(m, n - m)
  if (method == "direct") {
    return(data.frame(initial = target, switches = 0, attempts = 0, total = target))
  }
  # A fair start has the same distribution after complementing.
  # We can therefore do the calculation in terms of the smaller arm.
  prob <- if (method == "fair") { 1/2 } else { 3/8 }
  words <- if (method == "fair") { 1L } else { 3L }
  initial <- words * ceiling(n / 30)
  k <- 0:n
  p <- dbinom(k, n, prob)
  # From j marks we need n/j proposals on average to remove one.
  # Adding a mark means removing one from the unmarked group.
  remove <- c(0, cumsum(n / seq_len(n)))
  attempts <- ifelse(k > target,
                     remove[k + 1] - remove[target + 1],
                     remove[n - k + 1] - remove[n - target + 1])
  average <- sum(p * attempts)
  # Independent calculation from the probability of visiting each
  # count en route to the target. See near-balance/expected.R.
  down <- seq.int(target + 1, n)
  up <- seq.int(0, target - 1)
  check <- sum(pbinom(down - 1, n, prob, lower.tail = FALSE) * n / down) +
    sum(pbinom(up, n, prob) * n / (n - up))
  stopifnot(abs(average - check) < 1e-8)
  data.frame(initial, switches = sum(p * abs(k - target)),
             attempts = average, total = initial + average)
}

comparison <- function(d) {
  methods <- c("direct", "eighths", "fair", "libcoin")
  groups <- c("machine", "treated", "B")
  keys <- c(groups, "seed")
  stopifnot(setequal(d$method, methods), setequal(d$seed, 901:903),
            !anyDuplicated(d[c(keys, "method")]),
            all(is.finite(d$elapsed)), all(d$elapsed > 0))
  # Pair each time only with another time for the same design, machine,
  # draw count and seed. Do not rely on the order of the timed calls.
  wide <- reshape(d[c(keys, "method", "elapsed")], idvar = keys,
                  timevar = "method", direction = "wide")
  stopifnot(!anyNA(wide), nrow(wide) == 3 * nrow(unique(d[groups])))
  names(wide) <- sub("^elapsed[.]", "", names(wide))
  result <- aggregate(wide[methods], wide[groups], median)
  # Retain ties separately. With just three seeds a median difference
  # can arise even if one of the three comparisons goes the other way.
  counts <- list()
  for (name in methods[1:3]) {
    counts[[paste0(name, "_faster")]] <- wide[[name]] < wide$libcoin
    counts[[paste0(name, "_tied")]] <- wide[[name]] == wide$libcoin
  }
  pairs <- aggregate(as.data.frame(counts), wide[groups], sum)
  out <- merge(result, pairs, by = groups)
  out[order(out$machine, out$B, out$treated), ]
}
