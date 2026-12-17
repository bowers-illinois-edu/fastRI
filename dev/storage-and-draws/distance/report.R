# Compare the saved choices only after both machines have finished.
source("distance.R")
p <- read.csv("predictions.csv")
stopifnot(valid(p))

read_times <- function(machine) {
  x <- read.csv(paste0(machine, ".csv"))
  check_times(x)
  # Each task should use the same assignments at the same seed.
  for (g in split(x, list(x$n, x$m, x$seed, x$method), drop = TRUE)) {
    stopifnot(nrow(g) == 3, length(unique(g$rng)) == 1, length(unique(g$first)) == 1,
              g$joint[g$task == "labels"] == g$joint[g$task == "three"])
  }
  x[do.call(order, unname(as.list(x[keys]))), ]
}

laptop <- read_times("laptop")
koelsch <- read_times("koelsch")
for (key in c(keys, "rng", "hash", "first", "joint")) {
  stopifnot(identical(laptop[[key]], koelsch[[key]]))
}
a <- rbind(score(p[p$machine == "laptop", ], laptop),
           score(p[p$machine == "koelsch", ], koelsch))
stopifnot(nrow(a) == 72)
write.csv(a, "scores.csv", row.names = FALSE)

# Compare elapsed times even when neither rule picked the fastest method.
compare <- function(d) {
  changed <- d$pick != d$previous
  r <- d$predicted_ratio[changed] / d$previous_ratio[changed]
  ratios <- d[c("predicted_ratio", "previous_ratio", "fixed_ratio")]
  c(cases = nrow(d), changed = sum(changed), faster = sum(r < 1 - 1e-10),
    slower = sum(r > 1 + 1e-10), tied = sum(abs(r - 1) <= 1e-10),
    fastest = colSums(abs(ratios - 1) <= 1e-10),
    worst = vapply(ratios, max, numeric(1)),
    min_ms = min(d$ms_saved), max_ms = max(d$ms_saved))
}
groups <- c(list(all = a), split(a, a$machine), split(a, a$n))
print(round(t(vapply(groups, compare, compare(a))), 4))
print(a[a$pick != a$previous, c("machine", "task", "n", "m", "previous",
                                "pick", "winner", "ms_saved")], row.names = FALSE)
