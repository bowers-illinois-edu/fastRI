# In the working directory the copies of the original benchmark scripts
# share the private library. In the repository use the archived sources.
if (file.exists("boundary.R")) {
  source("boundary.R")
} else {
  source("../boundary/boundary.R")
}
targets <- c(640L, 660L, 820L, 880L, 902L)
designs_for <- function(phase) {
  stopifnot(phase %in% c("initial", "held"))
  all <- expand.grid(n = 2047:2049, m = targets)
  held <- all$n == 2049 & all$m != 820
  all[held == (phase == "held"), ]
}

# Compare complete sets of keys, not just the total number of rows.
check_times <- function(x, phase) {
  needed <- merge(designs_for(phase),
                  expand.grid(seed = 901:903, task = tasks, method = starts,
                              stringsAsFactors = FALSE))
  stopifnot(all(c(keys, "B", "elapsed") %in% names(x)),
            nrow(x) == nrow(needed), !anyDuplicated(x[keys]),
            nrow(merge(needed, x, by = keys)) == nrow(needed),
            all(x$B == 10000), all(is.finite(x$elapsed)), all(x$elapsed > 0))
  invisible(TRUE)
}

medians <- function(x, phase) {
  check_times(x, phase)
  d <- aggregate(elapsed ~ n + m + task + method, x, median)
  wide <- reshape(d, idvar = c("n", "m", "task"), timevar = "method",
                  direction = "wide")
  names(wide) <- sub("^elapsed[.]", "", names(wide))
  wide[order(wide$task, wide$n, wide$m), ]
}

validate <- function(p) {
  expected <- expand.grid(m = targets[targets != 820], task = tasks,
                          stringsAsFactors = FALSE)
  stopifnot(all(c("m", "task", "pick", starts) %in% names(p)),
            nrow(p) == nrow(expected), !anyDuplicated(p[c("m", "task")]),
            nrow(merge(p, expected, by = c("m", "task"))) == nrow(expected),
            all(p$pick %in% starts), all(is.finite(as.matrix(p[starts]))))
  invisible(TRUE)
}

forecast <- function(x) {
  d <- medians(x, "initial")
  # Same calculation as boundary/compare.R. Attribute the whole change
  # for the half start at 820 to retries. Use the same seed medians for
  # each task. Direct selection keeps its 2048 time.
  reference <- work(2049, 820, "fair")$proposals
  p <- d[d$n == 2048 & d$m != 820, c("m", "task", starts)]
  for (i in seq_len(nrow(p))) {
    anchor <- d[d$task == p$task[i] & d$m == 820, ]
    change <- anchor$fair[anchor$n == 2049] - anchor$fair[anchor$n == 2048]
    for (method in c("eighths", "fair")) {
      count <- work(2049, p$m[i], method)$proposals
      p[i, method] <- p[i, method] + change * count / reference
    }
  }
  p$pick <- apply(p[starts], 1, function(row) { starts[which.min(row)] })
  validate(p)
  p
}

check_saved <- function(path) {
  stopifnot(file.exists(path))
  p <- read.csv(path)
  stopifnot(setequal(p$machine, c("koelsch", "laptop")))
  for (g in split(p, p$machine)) {
    validate(g)
    picks <- apply(g[starts], 1, function(row) { starts[which.min(row)] })
    stopifnot(all(g$pick == picks))
  }
  TRUE
}

evaluate <- function(p, x) {
  validate(p)
  d <- medians(x, "held")
  a <- merge(d, p[c("task", "m", "pick")], by = c("task", "m"))
  best <- pmin(a$direct, a$eighths, a$fair)
  selected <- ifelse(100 * a$m < 32 * a$n, "direct",
                     ifelse(100 * a$m <= 43 * a$n, "eighths", "fair"))
  elapsed <- function(method) {
    as.matrix(a[starts])[cbind(seq_len(nrow(a)), match(method, starts))]
  }
  a$winner <- apply(a[starts], 1, function(row) { starts[which.min(row)] })
  a$ratio <- elapsed(a$pick) / best
  a$fixed <- elapsed(selected) / best
  a
}
