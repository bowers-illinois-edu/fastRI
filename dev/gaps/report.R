source("choose.R")
source("results.R")
timings <- list()
averages <- list()
sensitivity <- list()

for (host in c("laptop", "koelsch")) {
  training <- read.csv(paste0(host, "-train.csv"))
  choices <- read.csv(paste0(host, "-rules.csv"))
  stopifnot(all(training$phase == "training"), nrow(training) == 18 * 3 * 6,
            all(training$rule == training$method))
  train <- case_times(training)
  names(train)[-1] <- paste0("t_", names(train)[-1])
  features <- c("case", "phase", "gap", "full", "small", "p", "peak")
  train <- merge(train, unique(training[features]), by = "case")
  stopifnot(nrow(train) == 18)
  for (suffix in c("", "-stress")) {
    data <- read.csv(paste0(host, suffix, ".csv"))
    phase <- if (suffix == "") { "validation" } else { "stress" }
    stopifnot(all(data$phase == phase), all(data$host == host),
              all(data$error < 1e-9), !any(data$case %in% train$case))
    for (budget in c(2^21, 2^24)) {
      x <- data[data$budget == budget, ]
      times <- case_times(x)
      info <- unique(x[features])
      info <- info[match(times$case, info$case), ]
      stopifnot(!anyDuplicated(info$case))
      get_method <- function(rule) {
        rows <- x[x$trial == 1 & x$rule == rule, ]
        rows$method[match(times$case, rows$case)]
      }
      label <- data.frame(host, phase, mib = budget / 2^20)
      detail <- data.frame(label, times, p = info$p, peak = info$peak,
                           median_gap = info$gap, full_bytes = info$full,
                           small_bytes = info$small, use_size = get_method("size"),
                           use_gap = get_method("gap"), use_both = get_method("both"))
      timings[[length(timings) + 1L]] <- detail
      averages[[length(averages) + 1L]] <- data.frame(
        label, n = nrow(times), changes = sum(detail$use_size != detail$use_both),
        both_size = relative(times$both, times$size),
        both_small = relative(times$both, times$small),
        both_full = relative(times$both, times$full),
        both_map = relative(times$both, times$map),
        gap_small = relative(times$gap, times$small),
        size_small = relative(times$size, times$small))
      if (phase != "validation") { next }
      # Count distinct policies on validation cases among tied training
      # winners. Never use the validation times to change the saved rule.
      for (i in seq_len(nrow(choices))) {
        family <- choices$rule[i]
        grid <- grid_for(family)
        wins <- winning_rows(train, grid)
        saved <- unname(unlist(choices[i, c("gap", "bytes", "ratio")]))
        stopifnot(all(grid[wins[1], ] == saved))
        selections <- apply(grid[wins, , drop = FALSE], 1, function(r) {
          classify(info, r, budget)
        })
        stopifnot(all(selections[, 1] == get_method(family)))
        sensitivity[[length(sensitivity) + 1L]] <- data.frame(
          label, rule = family, training_ties = length(wins),
          distinct_choices = ncol(unique(selections, MARGIN = 2)),
          cases_affected = sum(apply(selections, 1, function(s) { length(unique(s)) > 1 })))
      }
    }
  }
}
detail <- do.call(rbind, timings)
summary <- do.call(rbind, averages)
sensitivity <- do.call(rbind, sensitivity)
a <- subset(detail, host == "laptop")
b <- subset(detail, host == "koelsch")
stopifnot(identical(a$case, b$case), all(abs(a$p / b$p - 1) < 1e-9),
          all(a$peak == b$peak), all(a$median_gap == b$median_gap))
write.csv(detail, "medians.csv", row.names = FALSE)
write.csv(summary, "summary.csv", row.names = FALSE)
write.csv(sensitivity, "ties.csv", row.names = FALSE)
print(summary, digits = 4, row.names = FALSE)
print(sensitivity, row.names = FALSE)
