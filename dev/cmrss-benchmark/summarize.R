# Run beside results.csv. Each checksum covers all confidence limits,
# the test result and the random-number state after the full calculation.
x <- read.csv("results.csv", stringsAsFactors = FALSE)
stopifnot(nrow(x) == 9, !anyNA(x), all(x$n == 500), all(x$draws == 20000),
          setequal(x$seed, 601:603), all(x$elapsed > 0), all(x$peak > 0))
for (trial in split(x, x$seed)) {
  stopifnot(setequal(paste(trial$method, trial$size),
                     c("native 1000", "fastperm 2000", "fastperm 20000")),
            length(unique(trial$checksum)) == 1)
}
rows <- lapply(split(x, x$size), function(d) {
  data.frame(method = d$method[1], size = d$size[1],
             seconds = median(d$elapsed), low = min(d$elapsed), high = max(d$elapsed),
             median_MiB = median(d$peak), max_MiB = max(d$peak))
})
print(do.call(rbind, rows), row.names = FALSE)
