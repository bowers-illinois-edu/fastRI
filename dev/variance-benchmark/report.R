# Reproduce the statistical comparisons from both result files. No clocks
# or memory peaks are used to decide whether two streams agree.
read_machine <- function(file) {
  x <- read.csv(file)
  fields <- c("design", "sampler", "task", "B", "seed")
  stopifnot(nrow(x) == 324, !anyDuplicated(x[fields]),
            length(unique(x$session)) == 108, all(x$draws == x$B))
  tests <- subset(x, task == "test")
  stopifnot(nrow(tests) == 162, all(tests$verified == tests$B),
            all(tests$rng == tests$replay_rng),
            all(abs(tests$p - (1 + tests$hits) / (1 + tests$B)) < 1e-14))
  x[do.call(order, unname(as.list(x[fields]))), ]
}
a <- read_machine("laptop.csv")
b <- read_machine("koelsch.csv")
# We compare exact counts, rather than the last printed decimal of p.
for (key in c("design", "sampler", "B", "seed", "task", "draws", "rng", "ties",
              "hits", "status", "first_labels", "verified")) {
  if (!identical(a[[key]], b[[key]])) {
    stop("Computers disagree on ", key)
  }
}

summarize <- function(x, machine) {
  # The parent measured one peak across all seeds of one task.
  rows <- lapply(split(x, x$session), function(g) {
    stopifnot(nrow(g) == 3, identical(sort(g$seed), 901:903),
              length(unique(g$peak_mib)) == 1)
    data.frame(g[1, c("design", "sampler", "B", "task", "peak_mib")],
               ms = round(1000 * median(g$elapsed), 3),
               cpu_ms = round(1000 * median(g$cpu), 3))
  })
  med <- do.call(rbind, rows)
  d <- merge(subset(med, task == "labels", select = -task),
             subset(med, task == "test", select = -task),
             by = c("design", "sampler", "B"), suffixes = c("_labels", "_test"))
  stopifnot(nrow(d) == 54)
  data.frame(machine, d)
}
d <- rbind(summarize(a, "laptop"), summarize(b, "koelsch"))
write.csv(d, "summary.csv", row.names = FALSE)

# Compare each method to cpp_rule on the same computer and design.
ref <- subset(d, sampler == "cpp_rule",
              select = c(machine, design, B, ms_labels, ms_test))
z <- merge(d, ref, by = c("machine", "design", "B"), suffixes = c("", "_rule"))
z$label_difference_ms <- z$ms_labels - z$ms_labels_rule
z$test_difference_ms <- z$ms_test - z$ms_test_rule
write.csv(z, "comparisons.csv", row.names = FALSE)
print(subset(z, B == 10000 & sampler %in% c("R", "cpp_rule", "private"),
             select = c(machine, design, sampler, ms_labels, ms_test,
                        peak_mib_labels, peak_mib_test)), row.names = FALSE)
