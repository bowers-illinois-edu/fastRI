# Verify every trial before computing the paired comparisons.
load_runs <- function(host, phase) {
  runs <- read.csv(paste0(host, "-", phase, ".csv"))
  methods <- if (phase == "switch") {
    c("map", "arrays", "after16", "after64", "after256", "after1024")
  } else {
    c("map", "arrays", "narrow")
  }
  cases <- c("extreme", "loss16", "loss32", "loss128", "loss256", "cutoff")
  expected <- expand.grid(n = c(64, 128), scenario = cases, trial = 1:6,
                          name = methods, stringsAsFactors = FALSE)
  stopifnot(!anyDuplicated(runs[names(expected)]), all(runs$host == host),
            nrow(runs) == nrow(expected),
            nrow(merge(expected, runs, by = names(expected))) == nrow(expected),
            all(is.finite(runs$seconds)), all(runs$seconds > 0),
            all(runs$relative_error < 1e-10), all(runs$bytes <= 2^24),
            all(abs(runs$p / pwilcox(runs$loss, runs$n / 2, runs$n / 2) - 1) < 1e-10))
  runs$phase <- phase
  runs
}

read_host <- function(host) {
  rbind(load_runs(host, "switch"), load_runs(host, "narrow"))
}
all_runs <- rbind(read_host("laptop"), read_host("koelsch"))
stopifnot(nrow(unique(all_runs[c("n", "scenario", "loss", "peak")])) == 12L)
all_runs$ms <- 1000 * all_runs$seconds
out <- aggregate(ms ~ phase + host + n + scenario + loss + p + peak +
                   name + bytes + moves + transferred, all_runs, median)
stopifnot(nrow(out) == 2 * 12 * (6 + 3))
write.csv(out, "summary.csv", row.names = FALSE)
print(subset(out, phase == "narrow" & n == 128, c(host, loss, name, bytes, ms)),
      row.names = FALSE, digits = 5)
print(max(all_runs$relative_error))

blocked <- rbind(read.csv("laptop-blocked.csv"), read.csv("koelsch-blocked.csv"))
expected <- expand.grid(host = c("laptop", "koelsch"), kind = c("ranks", "tied", "spread"),
                        target = c("cutoff", "maximum"), trial = 1:6,
                        name = c("map", "arrays", "narrow"), stringsAsFactors = FALSE)
stopifnot(nrow(blocked) == nrow(expected), !anyDuplicated(blocked[names(expected)]),
          nrow(merge(expected, blocked, by = names(expected))) == nrow(expected),
          all(blocked$seconds > 0), all(is.finite(blocked$seconds)),
          all(blocked$relative_error < 1e-11), all(blocked$bytes <= 2^24),
          nrow(unique(blocked[c("kind", "target", "peak", "p")])) == 6L)
blocked$ms <- 1000 * blocked$seconds
totals <- aggregate(ms ~ host + kind + target + p + name + peak + bytes,
                    blocked, median)
stopifnot(nrow(totals) == 36L)
write.csv(totals, "blocked-summary.csv", row.names = FALSE)
