# Run here after both comparisons. The two fastRI builds must agree
# with themselves across platforms and across ways of scoring a draw.
read_runs <- function(machine) {
  # All timings are written before replay. A full CSV alone does not
  # tell us that verification succeeded in the separate processes.
  log <- readLines(paste0(machine, "-replay.txt"))
  done <- grep("^verified ", log, value = TRUE)
  expected <- with(expand.grid(build = c("current", "prototype"),
                               m = c(4000, 6000, 5280)), paste("verified", build, m))
  stopifnot(identical(tail(log, 1), "finished"), length(done) == 6,
            setequal(done, expected))
  d <- read.csv(paste0(machine, ".csv"))
  trials <- expand.grid(treated = c(4000, 6000, 5280), B = c(1000, 10000),
                        seed = 901:903, build = c("current", "prototype"),
                        task = c("auto_test", "auto_sums", "cpp_auto", "libcoin_test"),
                        stringsAsFactors = FALSE)
  trials <- subset(trials, task != "libcoin_test" | build == "current")
  keys <- names(trials)
  stopifnot(nrow(d) == nrow(trials), !anyDuplicated(d[keys]),
            nrow(merge(d, trials, by = keys)) == nrow(trials),
            all(d$elapsed > 0), all(d$cpu > 0), all(d$process_peak_mib > 0))
  d <- d[do.call(order, d[keys]), ]
  tests <- subset(d, task %in% c("auto_test", "libcoin_test"))
  hits <- tests$p * (tests$B + 1) - 1
  stopifnot(all(abs(hits - round(hits)) < 1e-8), all(tests$ties >= 0),
            all(tests$ties <= round(hits)), all(round(hits) <= tests$B),
            all(tapply(tests$observed, tests$treated, function(x) {
              length(unique(x)) == 1
            })))
  sums <- subset(d, task == "auto_sums")
  full <- subset(d, task == "auto_test")
  labels <- subset(d, task == "cpp_auto")
  stopifnot(!anyNA(d$rng), !anyNA(tests$hash), identical(labels$rng, sums$rng),
            identical(sums$rng, full$rng), identical(sums$hash, full$hash))
  # Check the original library and libcoin against the earlier study.
  old <- rbind(read.csv(file.path("..", machine, "draws.csv")),
               read.csv(file.path("..", machine, "sums.csv")))
  current <- subset(d, build == "current")
  match_on <- c("treated", "B", "seed", "task", "rng", "hash", "ties", "observed")
  stopifnot(nrow(merge(current, old, by = match_on)) == nrow(current))
  d$machine <- machine
  d
}

laptop <- read_runs("laptop")
koelsch <- read_runs("koelsch")
compare <- c("treated", "B", "seed", "build", "task", "rng", "hash", "ties", "observed")
stopifnot(identical(laptop[compare], koelsch[compare]))
d <- rbind(laptop, koelsch)
d$method <- ifelse(d$task == "libcoin_test", "libcoin", d$build)
d$request <- ifelse(d$task == "cpp_auto", "labels",
                    ifelse(d$task == "auto_sums", "sums", "test"))
by_case <- cbind(elapsed, cpu, process_peak_mib) ~ machine + treated + B + request + method
results <- aggregate(by_case, d, median)
results$min_seconds <- aggregate(by_case, d, min)$elapsed
results$max_seconds <- aggregate(by_case, d, max)$elapsed
results <- results[order(results$request, results$B, results$machine,
                         results$treated, results$method), ]
write.csv(results, "summary.csv", row.names = FALSE, quote = FALSE)
print(subset(results, request == "test"))
cat(nrow(d), "timings verified\n")
