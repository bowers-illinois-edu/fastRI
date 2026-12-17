x <- read.csv("confirmation.csv", stringsAsFactors = FALSE)
x$budget <- x$n * x$size
stopifnot(nrow(x) == 80, !anyNA(x), all(x$draws * x$n == 2e7),
          setequal(x$budget, c(1e6, 1e7)), setequal(x$n, 10^(3:6)),
          setequal(x$method, c("direct", "whole")), setequal(x$trial, 4:8),
          all(x$seed == 1700 + x$trial), all(x$elapsed > 0), all(x$peak > 0),
          !anyDuplicated(x[c("n", "trial", "method", "budget")]))
for (d in split(x, list(x$n, x$trial))) {
  stopifnot(length(unique(d$rng)) == 1, length(unique(d$scores)) == 1)
}
groups <- split(x, list(x$n, x$method, x$budget))
rows <- lapply(groups, function(d) {
  data.frame(d[1, c("n", "draws", "method", "size", "budget")],
             seconds = median(d$elapsed), low = min(d$elapsed), high = max(d$elapsed),
             median_MiB = median(d$peak), max_MiB = max(d$peak))
})
s <- do.call(rbind, rows)
s <- s[order(s$method, s$n, s$budget), ]
write.csv(s, "confirmation-summary.csv", row.names = FALSE)
print(s, row.names = FALSE, digits = 5)
