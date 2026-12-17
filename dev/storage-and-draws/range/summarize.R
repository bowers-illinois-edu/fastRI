# Run in dev/storage-and-draws/range. Keep the original timing files.
source("analysis.R")
read_runs <- function(machine) {
  log <- trimws(readLines(paste0(machine, "-run.txt")))
  stopifnot(identical(tail(log, 3),
                      c("verified fair 4000", "verified fair 6000", "finished")))
  d <- read.csv(paste0(machine, ".csv"))
  plan <- expand.grid(treated = c(30:45, 55:70) * 100, B = c(1000, 10000),
                      seed = 901:903, method = c("direct", "eighths", "fair", "libcoin"),
                      stringsAsFactors = FALSE)
  keys <- names(plan)
  stopifnot(nrow(d) == 768, !anyDuplicated(d[keys]),
            nrow(merge(plan, d, by = keys)) == nrow(plan),
            !anyNA(d), all(d$cpu > 0), all(d$elapsed > 0),
            all(table(d$treated, d$B, d$seed, d$position) == 1),
            all(table(d$B, d$method, d$position) == 24),
            all(d$ties >= 0), all(d$hits >= d$ties), all(d$hits <= d$B),
            all(abs(d$p - (1 + d$hits) / (1 + d$B)) < 1e-14))
  d <- d[do.call(order, unname(d[keys])), ]
  # The shorter runs must be prefixes of the longer ones. Recover
  # the observed sum independently from the preassigned score vector.
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(63)
  y <- 3L - sample.int(5, 10000, replace = TRUE)
  stopifnot(all(d$observed == cumsum(y)[d$treated]),
            identical(d$hash[d$B == 1000], d$first[d$B == 10000]))
  # These methods were already timed at 40% and 60% in the last study.
  original <- if (machine == "laptop-repeat") { "laptop" } else { machine }
  old <- read.csv(file.path("..", "three-eighths", paste0(original, ".csv")))
  old <- subset(old, treated %in% c(4000, 6000) &
                  task %in% c("libcoin_test", "auto_test"))
  old$method <- ifelse(old$task == "libcoin_test", "libcoin",
                       ifelse(old$build == "prototype", "eighths", "direct"))
  match_on <- c(keys, "observed", "ties", "hash", "rng")
  stopifnot(nrow(old) == 36, nrow(merge(old, d, by = match_on)) == 36)
  # Elapsed times on these two hosts have millisecond resolution.
  # Avoid treating subtraction noise in proc.time() as a timing win.
  stopifnot(all(abs(d$elapsed - round(d$elapsed, 3)) < 1e-8))
  d$elapsed <- round(d$elapsed, 3)
  d$machine <- machine
  d
}

source("switch.R")
laptop <- read_runs("laptop")
again <- read_runs("laptop-repeat")
koelsch <- read_runs("koelsch")
checks <- c("method", "treated", "B", "seed", "position", "observed",
            "hits", "ties", "rng", "hash")
stopifnot(identical(laptop[checks], koelsch[checks]),
          identical(laptop[checks], again[checks]))
d <- rbind(laptop, koelsch)
results <- comparison(d)
stopifnot(nrow(results) == 128)
# Use only the original two runs to choose. We repeated the laptop
# timings with identical draws as a check on timing variation.
rules <- compare_rules(results)
write.csv(rules, "rules.csv", row.names = FALSE, quote = FALSE)
results <- rbind(results, comparison(again))
chosen <- evaluate(results, rules$lower[1], rules$upper[1])
write.csv(chosen, "summary.csv", row.names = FALSE, quote = FALSE)
calls <- list()
for (m in (30:45) * 100) {
  for (method in c("direct", "eighths", "fair")) {
    calls[[length(calls) + 1]] <- data.frame(smaller = m, method, cost(10000, m, method))
  }
}
write.csv(do.call(rbind, calls), "work.csv", row.names = FALSE, quote = FALSE)
cat("Verified", nrow(d), "timings plus", nrow(again), "laptop repeats.\n")
print(head(rules))
print(aggregate(relative ~ machine + B, chosen, max))
