source("designs.R")
source(if (file.exists("decision.R")) { "decision.R" } else { "../reuse-switch/decision.R" })
source("compare.R")
cases <- studies()
# R otherwise converts the exact printed representation to a double.
read_run <- function(file) {
  read.csv(file, colClasses = c(hexadecimal = "character"), stringsAsFactors = FALSE)
}
load_run <- function(file) {
  x <- read_run(file)
  stopifnot(nrow(x) == 600L, !anyDuplicated(x[c("id", "build", "B", "seed")]),
            all(x$verified == x$B), all(x$rng == x$replay_rng),
            identical(x$hexadecimal, sprintf("%a", (1 + x$hits) / (1 + x$B))))
  x[order(x$id, x$build, x$B, x$seed), ]
}
a <- load_run("laptop.csv")
b <- load_run("koelsch.csv")
# Compare the exact p-value in hexadecimal. Decimal output in write.table
# sometimes differed by one final digit in the earlier experiment.
fields <- c("id", "build", "B", "seed", "position", "reps", "verified",
            "sums", "labels", "rng", "hits", "ties", "hexadecimal")
stopifnot(all(vapply(fields, function(f) { identical(a[[f]], b[[f]]) }, logical(1))))
print(aggregate(verified ~ build, a, sum))

summarize <- function(id, count) {
  layout <- cases[[id]]
  n <- layout$widths
  m <- layout$counts
  eligible <- n >= 2048 & m > 0 & 50 * m <= n
  # Eligibility of a stratum does not imply that changing it will
  # save 5% over the entire study. Report such studies separately.
  type <- if (length(n) > 1) {
    "mixed"
  } else if (m == n %/% 200) {
    "half_percent"
  } else if (m == n %/% 50 - 1) {
    "below"
  } else if (m == n %/% 50) {
    "boundary"
  } else if (m == n %/% 50 + 1) {
    "above"
  } else {
    "four_percent"
  }
  results <- compare_both(a[a$id == id & a$B == count, ], b[b$id == id & b$B == count, ])
  data.frame(type, eligible = sum(eligible), units = sum(n), treated = sum(m), results)
}

out <- do.call(rbind, lapply(names(cases), function(id) {
  rbind(summarize(id, 1000), summarize(id, 10000))
}))
stopifnot(nrow(out) == 50L)
out$laptop_saved <- 100 * (1 - out$rule_laptop / out$baseline_laptop)
out$koelsch_saved <- 100 * (1 - out$rule_koelsch / out$baseline_koelsch)
write.csv(out, "summary.csv", row.names = FALSE)
print(out[c("id", "B", "eligible", "both", "always", "laptop_saved", "koelsch_saved")],
      row.names = FALSE, digits = 4)
print(with(out, table(type, B, both)))

# Check sensitivity to repeating the laptop run. Never replace
# primary results or count the repeats as additional seeds.
repeat_data <- rbind(read_run("repeat-laptop.csv"), read_run("repeat10-laptop.csv"))
repeat_data <- repeat_data[order(repeat_data$id, repeat_data$build,
                                repeat_data$B, repeat_data$seed), ]
other <- setdiff(names(a), "elapsed")
stopifnot(all(vapply(other, function(f) { identical(a[[f]], repeat_data[[f]]) }, logical(1))))
sensitivity <- do.call(rbind, lapply(seq_len(nrow(out)), function(i) {
  keep <- a$id == out$id[i] & a$B == out$B[i]
  compare_both(repeat_data[keep, ], b[keep, ])
}))
stopifnot(identical(out$id, sensitivity$id), identical(out$B, sensitivity$B))
sensitivity$type <- out$type
sensitivity$eligible <- out$eligible
sensitivity$original_both <- out$both
sensitivity$original_always <- out$always
write.csv(sensitivity, "sensitivity.csv", row.names = FALSE)
