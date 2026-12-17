# Run in this directory after both computers finish.
stopifnot(file.exists("laptop.csv"), file.exists("koelsch.csv"))
source("test-results.R")
source(if (file.exists("decision.R")) { "decision.R" } else { "../reuse-switch/decision.R" })
source("analysis.R")

summarize_host <- function(host) {
  x <- read_results(paste0(host, ".csv"))
  print(aggregate(verified ~ build, x, sum))
  g <- split(x, interaction(x$n, x$m, x$round, drop = TRUE))
  do.call(rbind, lapply(g, function(rows) {
    data.frame(host, rows[1, c("n", "m", "changed", "round", "B")], compare_pair(rows))
  }))
}

x <- rbind(summarize_host("laptop"), summarize_host("koelsch"))
x <- x[order(x$n, x$m, x$round, x$host), ]
stopifnot(nrow(x) == 264L)
write.csv(x, "comparisons.csv", row.names = FALSE)

# Show all tested counts including later gains and losses, even
# for sizes where an unchanged count makes the timings suspect.
groups <- split(x[x$B == 10000, ], interaction(x$n[x$B == 10000], x$m[x$B == 10000],
                                            drop = TRUE))
counts <- do.call(rbind, lapply(groups, function(g) {
  stopifnot(nrow(g) == 4L)
  laptop <- g$saved[g$host == "laptop"]
  koelsch <- g$saved[g$host == "koelsch"]
  data.frame(g[1, c("n", "m", "changed")], percent = 100 * g$m[1] / g$n[1],
             laptop_1 = laptop[1], laptop_2 = laptop[2],
             koelsch_1 = koelsch[1], koelsch_2 = koelsch[2],
             gains = sum(g$gain), losses = sum(g$loss),
             both_rounds = all(g$gain), flag = !g$changed[1] && any(g$gain | g$loss))
}))
counts <- counts[order(counts$n, counts$m), ]
write.csv(counts, "counts.csv", row.names = FALSE)
print(counts, digits = 3, row.names = FALSE)

limits <- do.call(rbind, lapply(sort(unique(x$n)), function(n) {
  g <- x[x$n == n, ]
  last <- last_supported(g)
  rows <- counts[counts$n == n, ]
  missed <- rows$m[rows$changed & !rows$both_rounds]
  wins <- rows$m[rows$changed & rows$both_rounds]
  data.frame(n, current = n %/% 50L, supported = last,
             first_miss = if (length(missed)) { min(missed) } else { NA_integer_ },
             flagged_counts = paste(rows$m[rows$flag], collapse = " "),
             all_wins = paste(wins, collapse = " "))
}))
write.csv(limits, "limits.csv", row.names = FALSE)
print(limits, row.names = FALSE)
