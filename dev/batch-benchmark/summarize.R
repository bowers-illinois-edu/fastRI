# Run in dev/batch-benchmark after collecting results.csv.
x <- read.csv("results.csv", stringsAsFactors = FALSE)
stopifnot(!anyDuplicated(x[c("n", "size", "method", "trial")]),
          all(x$n * x$draws == 2e7), all(x$seed == 1700 + x$trial),
          all(x$elapsed > 0), all(x$peak > 0), !anyNA(x))
for (n in 10^(3:6)) {
  cap <- 1e7 / n
  sizes <- unique(c(2^(0:floor(log2(cap))), cap, min(1000, cap)))
  d <- x[x$n == n, ]
  stopifnot(setequal(d$size, sizes), setequal(d$trial, 1:3),
            setequal(d$method, c("direct", "whole", "draw")),
            nrow(d) == length(sizes) * 3 * 3)
  for (trial in 1:3) {
    # All workers should stop at the same point in the random sequence.
    # Both scoring methods must produce the same ordered vector of sums.
    r <- d[d$trial == trial, ]
    stopifnot(length(unique(r$rng)) == 1,
              length(unique(r$scores[r$method != "draw"])) == 1)
  }
}
groups <- split(x, list(x$n, x$method, x$size), drop = TRUE)
summary_rows <- lapply(groups, function(d) {
  data.frame(d[1, c("n", "draws", "method", "size")],
             seconds = median(d$elapsed), low = min(d$elapsed), high = max(d$elapsed),
             median_MiB = median(d$peak), max_MiB = max(d$peak))
})
s <- do.call(rbind, summary_rows)
s <- s[order(s$n, s$method, s$size), ]
s$relative <- s$seconds / ave(s$seconds, s$n, s$method, FUN = min)
write.csv(s, "summary.csv", row.names = FALSE)
print(s[s$relative == 1 | s$n * s$size == 1e7, ], row.names = FALSE)
