# Run in dev/smaller-group/public with the four files saved below.
# Use the same checks as the earlier pair and smaller-group comparisons.
read_times <- function(machine, study) {
  d <- read.csv(paste0(study, "-", machine, ".csv"))
  if (study == "main") {
    expected <- expand.grid(n = c(10000, 100000), design = c("other", "mixed", "pairs", "complete"),
                            B = c(1000, 10000), seed = 901:903,
                            method = c("cpp", "cpp_pairs", "cpp_smaller", "libcoin"))
    expected <- subset(expected, !(n == 100000 & design == "complete") &
                         (method != "cpp_pairs" | design %in% c("pairs", "mixed")))
  } else {
    expected <- expand.grid(n = 10000, design = "complete", B = c(1000, 10000),
                            seed = 901:906, method = c("cpp_smaller", "smaller", "libcoin"))
  }
  keys <- d[names(expected)]
  stopifnot(nrow(keys) == nrow(expected), !anyDuplicated(keys),
            nrow(merge(keys, expected)) == nrow(expected),
            all(d$task == "test"), all(d$elapsed > 0), all(d$peak_mib > 0),
            all(0 <= d$ties & d$ties <= d$hits & d$hits <= d$B),
            all(abs(d$p - (1 + d$hits) / (1 + d$B)) < 1e-14))
  lib <- subset(d, method == "libcoin")
  stopifnot(all(abs(lib$native - lib$hits / lib$B) < 1e-14))
  # Every method must start with the same observed statistic.
  stopifnot(!anyDuplicated(unique(d[c("n", "design", "observed")])[c("n", "design")]))
  d[order(d$n, d$design, d$B, d$seed, d$method), ]
}

check_same_draws <- function(a, b, keys, count) {
  # The first hash covers the ordered sums and the final state of R's
  # random number generator. The second covers the final state alone.
  stats <- c("observed", "hits", "ties", "sha256", "rng")
  stopifnot(!anyDuplicated(a[keys]), !anyDuplicated(b[keys]),
            nrow(merge(a, b, by = keys)) == count,
            nrow(merge(a, b, by = c(keys, stats))) == count)
}

keys <- c("n", "design", "B", "seed")
for (study in c("main", "repeat")) {
  mac <- read_times("laptop", study)
  linux <- read_times("koelsch", study)
  check_same_draws(mac, linux, c(keys, "method"), nrow(mac))
  if (study == "main") {
    # Both public options use exactly the same code on pairs alone.
    pairs <- subset(mac, design == "pairs")
    check_same_draws(subset(pairs, method == "cpp_pairs"),
                     subset(pairs, method == "cpp_smaller"), keys, 12)
    old <- do.call(rbind, lapply(list.files("../timing", "^laptop-.*csv$", full.names = TRUE), read.csv))
    old <- subset(old, task == "test" & seed <= 903)
    # Each earlier result has exactly one counterpart in this design.
    old$method[old$method == "current" & old$design %in% c("mixed", "pairs")] <- "cpp_pairs"
    old$method[old$method == "current"] <- "cpp"
    old$method[old$method == "smaller"] <- "cpp_smaller"
    check_same_draws(mac, old, c(keys, "method"), 108)
    # Verify separately how many prototype results we reproduced.
    check_same_draws(subset(mac, method == "cpp_smaller"),
                     subset(old, method == "cpp_smaller"), keys, 38)
    main <- mac
  } else {
    check_same_draws(subset(mac, method == "cpp_smaller"),
                     subset(mac, method == "smaller"), keys, 12)
    check_same_draws(main, mac, c(keys, "method"), 12)
  }
  d <- rbind(data.frame(machine = "laptop", mac),
             data.frame(machine = "koelsch", linux))
  values <- cbind(elapsed, peak_mib) ~ machine + n + design + B + method
  med <- aggregate(values, data = d, FUN = median)
  med$min_s <- aggregate(values, data = d, FUN = min)$elapsed
  high <- aggregate(values, data = d, FUN = max)
  med$max_s <- high$elapsed
  med$max_peak_mib <- high$peak_mib
  med <- med[order(med$n, med$design, med$B, med$machine, med$method), ]
  names(med)[6:7] <- c("median_s", "median_peak_mib")
  write.csv(med, paste0(study, "-summary.csv"), row.names = FALSE, quote = FALSE)
  cat(study, nrow(d), "measurements verified\n")
}
