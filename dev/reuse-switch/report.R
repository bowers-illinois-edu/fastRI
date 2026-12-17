# Run after both workers finish. The same final random state and the
# same hash of the ordered replayed assignments must hold across hosts.
source("designs.R")
source("decision.R")
key <- c("n", "m", "task", "B", "seed", "build")
load_machine <- function(machine) {
  d <- read.csv(paste0(machine, ".csv"))
  stopifnot(nrow(d) == nrow(designs()) * 2 * 2 * 4 * 2,
            !anyDuplicated(d[key]), all(d$verified == d$B))
  d[do.call(order, d[key]), ]
}
# Both hosts compare every exported p-value with their own write.table
# output. Verify that they agreed before conversion to decimal text.
probability_hash <- function(machine) {
  lines <- readLines(paste0("p-", machine, ".txt"))
  hashes <- strsplit(grep("^1000+ ", lines, value = TRUE), " ")
  stopifnot(length(hashes) == 2L)
  vapply(hashes, function(fields) { fields[2] }, character(1))
}
stopifnot(identical(probability_hash("laptop"), probability_hash("koelsch")))
a <- load_machine("laptop")
b <- load_machine("koelsch")
print(table(a$B, a$p != b$p))
# Use the exact numerators and denominators for cross-platform comparison.
for_tests <- a$task == "test"
stopifnot(identical((a$hits[for_tests]+1)/(a$B[for_tests]+1),
                    (b$hits[for_tests]+1)/(b$B[for_tests]+1)))
same <- c(key, "reps", "position", "draws", "verified", "rng", "replay_rng",
          "labels", "sums", "ties", "hits")
stopifnot(all(vapply(same, function(f) { identical(a[[f]], b[[f]]) }, logical(1))))
print(aggregate(verified ~ task + build, a, sum))

by_point <- c("n", "m", "task", "B")
summary_times <- function(x) {
  groups <- split(x, x[by_point], drop = TRUE)
  do.call(rbind, lapply(groups, compare_times))
}
d <- merge(summary_times(a), summary_times(b), by = by_point,
           suffixes = c("_laptop", "_koelsch"))
stopifnot(nrow(d) == nrow(designs()) * 4L)
d$k <- pmin(d$m, d$n - d$m)
d$arm <- ifelse(d$m == d$k, "treated", "control")
d$laptop <- d$better_laptop
d$koelsch <- d$better_koelsch
d$better_laptop <- d$better_koelsch <- NULL
d$ratio_laptop <- d$baseline_laptop / d$reuse_laptop
d$ratio_koelsch <- d$baseline_koelsch / d$reuse_koelsch
d <- d[order(d$n, d$arm, d$task, d$B, d$k), ]
cuts <- thresholds(d)
cuts <- cuts[order(cuts$task, cuts$arm, cuts$n), ]
stopifnot(nrow(cuts) == 20L, all(cuts$confirmed <= cuts$chosen))

# Evaluate the initial choice without replacing it by the more
# restrictive range that uses information from the longer runs.
out <- merge(d, cuts, by = c("n", "arm", "task"))
stopifnot(nrow(out) == nrow(d))
out$use_reuse <- out$k <= out$chosen
out$both <- out$laptop & out$koelsch
out <- out[order(out$n, out$task, out$arm, out$k, out$B), ]
write.csv(out, "comparisons.csv", row.names = FALSE)
write.csv(cuts, "thresholds.csv", row.names = FALSE)
print(cuts, row.names = FALSE)
long <- subset(out, B == 10000)
print(with(long, table(task, use_reuse, both)))
# Expose the size of any missed opportunities or slowdowns on
# either machine, without treating isolated wins as a general rule.
for (machine in c("laptop", "koelsch")) {
  ratio <- long[[paste0("ratio_", machine)]]
  print(machine)
  print(tapply(ratio, list(long$task, long$use_reuse), min))
  print(tapply(ratio, list(long$task, long$use_reuse), max))
}
