# From dev/smaller-group/range, check both experiments before writing
# their separate summary tables. For each machine compare the new option
# to the method we intended it to reproduce in the private experiment.
counts <- c(4000, 4500, 4800, 5200, 5500, 6000)
keys <- c("treated", "B", "seed", "method")
compare <- c(keys, "observed", "ties", "hits", "sha256", "rng")

read_runs <- function(machine, public) {
  file <- paste0(machine, ".csv")
  folder <- if (public) { "public" } else { "." }
  d <- read.csv(file.path(folder, file))
  sizes <- if (public) { c(counts, 5000, 5280) } else { counts }
  first <- if (public) { "cpp_auto" } else { "prototype" }
  schedule <- expand.grid(treated = sizes, B = c(1000, 10000), seed = 901:906,
                          method = c(first, "cpp_smaller", "libcoin"))
  stopifnot(nrow(d) == nrow(schedule), !anyDuplicated(d[keys]),
            nrow(merge(d, schedule, by = keys)) == nrow(schedule),
            all(d$n == 10000), all(d$task == "test"),
            all(d$design == ifelse(d$treated == 5280, "other", "complete")),
            all(d$elapsed > 0), all(d$peak_mib > 0), all(d$ties >= 0),
            all(d$ties <= d$hits), all(d$hits <= d$B),
            all(abs(d$p - (1 + d$hits) / (1 + d$B)) < 1e-14))
  lib <- subset(d, method == "libcoin")
  stopifnot(all(abs(lib$native - lib$hits / lib$B) < 1e-14))
  position <- rep(1:3, nrow(d) / 3)
  stopifnot(all(table(d$treated, d$B, d$method, position) == 2))
  if (public) {
    # Compare all complete designs. The 50% results come from the
    # earlier study. In the public study 5,280 identifies mixed strata.
    old <- read.csv(file)
    prior <- read.csv(file.path("..", "near-balance", "prototype", file))
    old <- rbind(old, subset(prior, treated == 5000))
    complete <- subset(d, design == "complete")
    complete$method[complete$method == "cpp_auto"] <- ifelse(
      complete$treated[complete$method == "cpp_auto"] %in% c(4000, 6000),
      "cpp_smaller", "prototype")
    # Keep the repeated cpp_smaller rows. Both public methods should
    # reproduce the same checksums at 40% and 60%.
    stopifnot(!anyDuplicated(old[keys]),
              nrow(merge(complete, old, by = compare)) == nrow(complete))
  }
  data.frame(machine = machine, d)
}

for (public in c(FALSE, TRUE)) {
  mac <- read_runs("laptop", public)
  linux <- read_runs("koelsch", public)
  stopifnot(identical(mac[compare], linux[compare]))
  d <- rbind(mac, linux)
  values <- cbind(elapsed, peak_mib) ~ machine + B + design + treated + method
  med <- aggregate(values, d, median)
  med$min_s <- aggregate(values, d, min)$elapsed
  high <- aggregate(values, d, max)
  med$max_s <- high$elapsed
  med$max_peak_mib <- high$peak_mib
  names(med)[6:7] <- c("median_s", "median_peak_mib")
  med <- med[order(med$B, med$treated, med$machine, med$method), ]
  file <- if (public) { "public/summary.csv" } else { "summary.csv" }
  write.csv(med, file, row.names = FALSE, quote = FALSE)
  cat(nrow(d), "measurements verified for", file, "\n")

  # Also compare like seeds within each machine.
  d$method[d$method %in% c("prototype", "cpp_auto")] <- "candidate"
  pairs <- reshape(d[c("machine", keys, "elapsed")],
                   idvar = c("machine", "B", "treated", "seed"),
                   timevar = "method", direction = "wide")
  stopifnot(nrow(pairs) * 3 == nrow(d), !anyNA(pairs))
  pairs$before_libcoin <- with(pairs, elapsed.candidate < elapsed.libcoin)
  pairs$before_smaller <- with(pairs, elapsed.candidate < elapsed.cpp_smaller)
  print(aggregate(cbind(before_libcoin, before_smaller) ~ machine + B + treated,
                  pairs, sum))
}
