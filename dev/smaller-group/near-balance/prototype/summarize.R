# Check the complete schedule before comparing median elapsed times.
read_times <- function(machine) {
  d <- read.csv(paste0(machine, ".csv"))
  expected <- expand.grid(treated = c(4900, 5000, 5100), B = c(1000, 10000),
                          seed = 901:906, method = c("prototype", "cpp_smaller", "libcoin"))
  keys <- d[names(expected)]
  stopifnot(nrow(d) == nrow(expected), !anyDuplicated(keys),
            nrow(merge(keys, expected)) == nrow(expected),
            all(d$n == 10000), all(d$design == "complete"), all(d$task == "test"),
            all(d$elapsed > 0), all(d$peak_mib > 0), all(d$ties >= 0),
            all(d$ties <= d$hits), all(d$hits <= d$B),
            all(abs(d$p - (1 + d$hits) / (1 + d$B)) < 1e-14))
  lib <- subset(d, method == "libcoin")
  stopifnot(all(abs(lib$native - lib$hits / lib$B) < 1e-14))
  position <- rep(1:3, nrow(d) / 3)
  stopifnot(all(table(d$treated, d$B, d$method, position) == 2))
  d
}

mac <- read_times("laptop")
linux <- read_times("koelsch")
# The first hash includes every ordered sum and R's final random state.
# The second covers the state alone.
compare <- c("treated", "B", "seed", "method", "observed", "hits", "ties", "sha256", "rng")
stopifnot(identical(mac[compare], linux[compare]))
# At 50% both builds should produce the same labels for each seed.
# Here we can compare the sums and final random state for all runs.
for (machine in c("laptop", "koelsch")) {
  current <- if (machine == "laptop") { mac } else { linux }
  balanced <- subset(current, treated == 5000)
  stopifnot(nrow(merge(subset(balanced, method == "prototype"),
                       subset(balanced, method == "cpp_smaller"),
                       by = setdiff(compare, "method"))) == 12)
  # Match the public methods to their results in the earlier comparison.
  old <- read.csv(file.path("..", paste0(machine, ".csv")))
  baseline <- subset(current, method != "prototype")
  stopifnot(nrow(merge(baseline, old, by = compare)) == 72)
}

d <- rbind(data.frame(machine = "laptop", mac), data.frame(machine = "koelsch", linux))
values <- cbind(elapsed, peak_mib) ~ machine + B + treated + method
med <- aggregate(values, data = d, FUN = median)
med$min_s <- aggregate(values, data = d, FUN = min)$elapsed
high <- aggregate(values, data = d, FUN = max)
med$max_s <- high$elapsed
med$max_peak_mib <- high$peak_mib
names(med)[5:6] <- c("median_s", "median_peak_mib")
med <- med[order(med$B, med$treated, med$machine, med$method), ]
write.csv(med, "summary.csv", row.names = FALSE, quote = FALSE)
cat(nrow(d), "measurements verified\n")

# Compare like seeds, never assume the time order from the medians.
paired <- reshape(d[c("machine", "B", "treated", "seed", "method", "elapsed")],
                  idvar = c("machine", "B", "treated", "seed"),
                  timevar = "method", direction = "wide")
stopifnot(nrow(paired) == 72, !anyNA(paired))
paired$before_libcoin <- with(paired, elapsed.prototype < elapsed.libcoin)
paired$before_current <- with(paired, elapsed.prototype < elapsed.cpp_smaller)
print(aggregate(cbind(before_libcoin, before_current) ~ machine + B + treated,
                paired, sum))
