# Exploratory. Use only the 410-treated half-start change to estimate
# the time of retries for this output on this machine. Set 410 aside
# when checking which method is fastest in the other designs.
d <- read.csv("summary.csv")
w <- read.csv("expected.csv")
rows <- list()
for (g in split(d, list(d$machine, d$task))) {
  for (m in c(320, 330, 440, 451)) {
    before <- g[g$n == 1024 & g$m == m, ]
    after <- g[g$n == 1025 & g$m == m, ]
    change <- g$fair[g$n == 1025 & g$m == 410] - g$fair[g$n == 1024 & g$m == 410]
    proposals <- w[w$n == 1025 & w$m == m, ]
    methods <- c("direct", "eighths", "fair")
    count <- proposals$proposals[match(methods, proposals$method)]
    ref <- w$proposals[w$n == 1025 & w$m == 410 & w$method == "fair"]
    stopifnot(nrow(before) == 1, nrow(after) == 1, length(ref) == 1, count[1] == 0)
    baseline <- unlist(before[methods], use.names = FALSE)
    actual <- unlist(after[methods], use.names = FALSE)
    estimated <- baseline + change * count / ref
    pick <- which.min(estimated)
    rows[[length(rows) + 1]] <- data.frame(machine = g$machine[1], task = g$task[1],
      m, change, predicted = methods[pick], winner = methods[which.min(actual)],
      ratio = actual[pick] / min(actual), rule = after$ratio,
      same_as_before = actual[which.min(baseline)] / min(actual))
  }
}
r <- do.call(rbind, rows)
stopifnot(nrow(r) == 24, all(is.finite(r$ratio)))
write.csv(r, "comparison.csv", row.names = FALSE)
print(colSums(abs(r[c("ratio", "rule", "same_as_before")] - 1) < 1e-10))
print(table(r$machine, r$m, r$predicted))
