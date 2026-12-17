x <- read.csv("four-results.csv", stringsAsFactors = FALSE)
stopifnot(nrow(x) == 36, !anyNA(x), all(x$elapsed > 0), all(x$peak > 0),
          setequal(x$method, c("CMRSS", "RItools", "riposte", "fastperm")),
          setequal(x$width, c(2, 10, 50)), setequal(x$seed, 801:803),
          !anyDuplicated(x[c("method", "width", "seed")]))
rows <- lapply(split(x, list(x$method, x$width)), function(d) {
  data.frame(method = d$method[1], units_per_block = d$width[1],
             seconds = median(d$elapsed), low = min(d$elapsed), high = max(d$elapsed),
             median_MiB = median(d$peak), max_MiB = max(d$peak))
})
s <- do.call(rbind, rows)
write.csv(s, "four-summary.csv", row.names = FALSE)
print(s, row.names = FALSE)
