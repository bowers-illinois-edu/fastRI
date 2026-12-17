# Each method must agree with the others for the same draw count and seed.
# Keep the individual observations to show timing variation across runs.
laptop <- "--laptop" %in% commandArgs(trailingOnly = TRUE)
input <- if (laptop) { "laptop.csv" } else { "results.csv" }
output <- if (laptop) { "laptop-summary.csv" } else { "summary.csv" }
counts <- if (laptop) { c(1000, 10000) } else { c(10000, 100000, 1000000) }
x <- read.csv(input, stringsAsFactors = FALSE)
stopifnot(nrow(x) == 9 * length(counts), !anyNA(x), all(x$n == 1000),
          setequal(x$draws, counts),
          setequal(x$seed, 701:703),
          setequal(x$method, c("native", "split", "fastperm")),
          !anyDuplicated(x[c("method", "seed", "draws")]),
          all(x$p > 0 & x$p < 1), all(x$finite > 0),
          all(x$elapsed > 0), all(x$peak > 0))
for (trial in split(x, list(x$draws, x$seed))) {
  stopifnot(nrow(unique(trial[c("sums", "p", "limits", "rng")])) == 1)
}
rows <- lapply(split(x, list(x$method, x$draws)), function(d) {
  data.frame(draws = d$draws[1], method = d$method[1],
             seconds = median(d$elapsed), low = min(d$elapsed), high = max(d$elapsed),
             median_MiB = median(d$peak), max_MiB = max(d$peak))
})
s <- do.call(rbind, rows)
s <- s[order(s$draws, match(s$method, c("native", "split", "fastperm"))), ]
write.csv(s, output, row.names = FALSE)
print(s, row.names = FALSE, digits = 6)
print(subset(x, method == "native", select = c(draws, seed, p, finite)), row.names = FALSE)
