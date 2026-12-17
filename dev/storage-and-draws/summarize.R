# Run in dev/storage-and-draws with laptop and koelsch subdirectories.
# Save the medians only after verifying the trial counts and p-values.
read_runs <- function(machine) {
  a <- read.csv(file.path(machine, "draws.csv"), colClasses = c(rng = "character",
                                                               hash = "character"))
  a <- rbind(a, read.csv(file.path(machine, "sums.csv"),
                         colClasses = c(rng = "character", hash = "character")))
  b <- read.csv(file.path(machine, "budgets.csv"))
  t <- read.csv(file.path(machine, "storage.csv"))
  stopifnot(nrow(a) == 288, nrow(b) == 96, nrow(t) == 192,
            all(t$elapsed > 0), all(t$cpu > 0), all(t$calls > 0),
            all(a$process_peak_mib > 0), all(a$elapsed > 0), all(a$cpu > 0),
            all(abs(b$p / b$expected - 1) < 1e-10),
            all(table(b$name, b$mib) == 1),
            all(table(t$name, t$trial, t$method) == 1),
            setequal(t$name, b$name),
            setequal(t$method, c("map", "array")),
            setequal(b$mib, c(0, 2, 8, 16, 32, 64)))
  for (m in c(100, 1000, 4000, 4800, 5000, 5200, 6000, 9000, 5280)) {
    rows <- a[a$treated == m, ]
    methods <- c("cpp_auto", "auto_sums", "R", "auto_test", "libcoin_test")
    if (m %in% c(4800, 5200, 5280)) {
      methods <- c(methods, "cpp_smaller")
    }
    stopifnot(setequal(rows$task, methods), setequal(rows$B, c(1000, 10000)),
              setequal(rows$seed, 901:903), all(table(rows$task, rows$seed, rows$B) == 1))
    tests <- rows[!is.na(rows$p), ]
    # Both tests count ties and add the observed assignment once.
    hits <- tests$p * (tests$B + 1) - 1
    stopifnot(nrow(tests) == 12, length(unique(tests$observed)) == 1,
              all(abs(hits - round(hits)) < 1e-8), all(round(hits) >= tests$ties),
              all(round(hits) <= tests$B), all(!is.na(tests$hash)))
  }
  a <- a[order(a$treated, a$task, a$B, a$seed), ]
  stopifnot(identical(a$rng[a$task == "cpp_auto"], a$rng[a$task == "auto_test"]))
  stopifnot(identical(a$rng[a$task == "auto_sums"], a$rng[a$task == "auto_test"]),
            identical(a$hash[a$task == "auto_sums"], a$hash[a$task == "auto_test"]))
  a$machine <- b$machine <- t$machine <- machine
  list(draws = a, budgets = b, timing = t)
}
laptop <- read_runs("laptop")
koelsch <- read_runs("koelsch")
# Compare each sampler with itself across machines. Different samplers
# generally produce different ordered sums from the same seed.
for (item in c("treated", "task", "B", "seed", "rng", "hash", "ties")) {
  stopifnot(identical(laptop$draws[[item]], koelsch$draws[[item]]))
}
stopifnot(identical(laptop$budgets$states, koelsch$budgets$states))
draws <- rbind(laptop$draws, koelsch$draws)
peaks <- unique(draws[c("machine", "treated", "task", "process_peak_mib")])
stopifnot(nrow(peaks) == 96)
write.csv(peaks, "process-peaks.csv", row.names = FALSE)
medians <- aggregate(cbind(elapsed, cpu) ~ machine + treated + task + B,
                     draws, median)
write.csv(medians, "draws-summary.csv", row.names = FALSE)

timing <- rbind(laptop$timing, koelsch$timing)
timing$elapsed_ms <- 1000 * timing$elapsed / timing$calls
timing$cpu_ms <- 1000 * timing$cpu / timing$calls
times <- aggregate(cbind(elapsed_ms, cpu_ms) ~ machine + name + method, timing, median)
limits <- rbind(laptop$budgets, koelsch$budgets)
# Every limit uses either the measured array or the measured map.
# The medians are from the two forced methods, not repeated per budget.
designs <- unique(limits[c("machine", "name", "n", "scale", "loss", "states",
                            "required", "expected")])
stopifnot(nrow(designs) == 32)
results <- merge(designs, times, by = c("machine", "name"))
stopifnot(nrow(results) == 64)
write.csv(results, "storage-summary.csv", row.names = FALSE)
cat("Verified both machines and wrote both summaries.\n")
