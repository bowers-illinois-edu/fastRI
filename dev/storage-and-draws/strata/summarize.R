# Run from dev/storage-and-draws/strata. No library from the private
# build is needed to verify the saved timings.
source("study.R")
source("analysis.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
cases <- designs()
key <- c("id", "B", "seed", "method")
plan <- expand.grid(id = names(cases), B = c(1000, 10000), seed = 901:903,
                    method = c(names(samplers), "libcoin"), stringsAsFactors = FALSE)

check_machine <- function(machine) {
  log <- trimws(readLines(paste0(machine, "-run.txt")))
  stopifnot(identical(tail(log, 4), c("verified previous", "verified interior",
                                      "verified boundary", "finished")))
  d <- read.csv(paste0(machine, ".csv"))
  stopifnot(nrow(d) == 4284, !anyDuplicated(d[key]),
            nrow(merge(d, plan, by = key)) == nrow(plan),
            all(table(d$id, d$seed, d$B, d$position) == 1),
            all(table(d$id, d$position, d$method) == 1),
            all(d$elapsed > 0), all(d$cpu >= 0),
            all(abs(d$elapsed - round(d$elapsed, 3)) < 1e-8),
            all(0 <= d$ties & d$ties <= d$hits & d$hits <= d$B),
            all(abs(d$p - (1 + d$hits) / (1 + d$B)) < 1e-14),
            !anyNA(d$hash), !anyNA(d$rng))
  d <- d[do.call(order, unname(d[key])), ]
  d$elapsed <- round(d$elapsed, 3)
  stopifnot(identical(d$hash[d$B == 1000], d$first[d$B == 10000]))
  for (name in names(cases)) {
    a <- cases[[name]]
    sub <- d[d$id == name, ]
    sizes <- as.numeric(table(a$block))
    counts <- as.numeric(tapply(a$z, a$block, sum))
    stopifnot(all(sub$observed == sum(a$y[a$z == 1])),
              all(sub$units == length(a$z)), all(sub$treated == sum(a$z)),
              all(sub$strata == length(sizes)))
    if (length(unique(sizes)) == 1) {
      stopifnot(all(sub$width == sizes[1]), all(sub$count == counts[1]))
      for (name_auto in c("rule", "current")) {
        forced <- selected(sizes[1], counts[1], name_auto == "current")
        stopifnot(identical(sub$hash[sub$method == forced], sub$hash[sub$method == name_auto]),
                  identical(sub$rng[sub$method == forced], sub$rng[sub$method == name_auto]))
      }
    } else {
      stopifnot(all(is.na(sub$width)), all(is.na(sub$count)))
      if (name == "interior") {
        stopifnot(identical(sub$hash[sub$method == "rule"], sub$hash[sub$method == "eighths"]),
                  identical(sub$rng[sub$method == "rule"], sub$rng[sub$method == "eighths"]))
      }
    }
  }

  # In the earlier design the only new choice occurs at 40% treated,
  # so the new rule must reproduce the 3/8 prototype at every seed.
  original <- if (machine == "laptop-repeat") { "laptop" } else { machine }
  old <- read.csv(file.path("..", "three-eighths", paste0(original, ".csv")))
  old <- subset(old, treated == 5280 & task %in% c("auto_test", "libcoin_test"))
  old$method <- ifelse(old$task == "libcoin_test", "libcoin",
                       ifelse(old$build == "prototype", "rule", "current"))
  by <- c("B", "seed", "method", "observed", "ties", "rng", "hash")
  stopifnot(nrow(old) == 18, nrow(merge(old, subset(d, id == "previous"), by = by)) == 18)
  d$machine <- machine
  d
}

laptop <- check_machine("laptop")
koelsch <- check_machine("koelsch")
again <- check_machine("laptop-repeat")
same <- c(key, "units", "strata", "width", "count", "observed", "ties", "hits",
          "position", "hash", "rng")
stopifnot(identical(laptop[same], koelsch[same]), identical(laptop[same], again[same]))
data <- rbind(laptop, koelsch)
medians <- compare(data)
stopifnot(nrow(medians) == 476)

rules <- by_width(medians)
stopifnot(nrow(rules) == 612)
write.csv(rules, "rules.csv", row.names = FALSE, quote = FALSE)
# Can one pair of cutoffs cover all four sizes? Use the same criterion
# across the 232 first-run comparisons as in the 10,000-unit study.
pooled <- subset(medians, !is.na(width))
pooled$treated <- 10000 * pooled$count / pooled$width
common <- compare_rules(pooled)
stopifnot(nrow(common) == 153, nrow(subset(pooled, B == 10000)) == 232)
write.csv(common, "common.csv", row.names = FALSE, quote = FALSE)

# The repeated laptop timings check the first comparison. They do not
# count a second time when comparing possible cutoff rules above.
medians <- rbind(medians, compare(again))
write.csv(medians, "summary.csv", row.names = FALSE, quote = FALSE)
# A call to the automatic sampler and a call forcing its choice use
# identical draws but can have different elapsed times. Use the first
# to report speed and the second to compare hypothetical cutoffs.
uniform <- subset(medians, !is.na(width))
uniform$per_method <- with(uniform, ifelse(selected(width, count) == "direct", direct,
                                          ifelse(selected(width, count) == "fair", fair, eighths)))
best <- with(uniform, pmin(direct, eighths, fair))
uniform$ratio <- uniform$per_method / best
by_case <- split(uniform, list(uniform$width, uniform$machine, uniform$B))
out <- lapply(by_case, function(x) {
  data.frame(machine = x$machine[1], B = x$B[1], width = x$width[1],
             cases = nrow(x), best = sum(x$ratio == 1), worst = max(x$ratio),
             mean_ratio = mean(x$ratio), faster_current = sum(x$rule < x$current),
             tied_current = sum(x$rule == x$current), faster_libcoin = sum(x$rule < x$libcoin),
             tied_libcoin = sum(x$rule == x$libcoin))
})
write.csv(do.call(rbind, out), "by-width.csv", row.names = FALSE, quote = FALSE)
# The two automatic choices agree outside this interval. Differences
# there measure timing variation or the cost of choosing a method.
changed <- subset(uniform, selected(width, count) != selected(width, count, TRUE))
stopifnot(all(table(changed$B, changed$machine) == 92))
effects <- aggregate(cbind(faster = rule < current, tied = rule == current,
                           slower = rule > current, faster_libcoin = rule < libcoin,
                           tied_libcoin = rule == libcoin) ~ machine + B, changed, sum)
write.csv(effects, "changed.csv", row.names = FALSE, quote = FALSE)
cat("Verified", nrow(data), "timings and", nrow(again), "laptop repeats.\n")
