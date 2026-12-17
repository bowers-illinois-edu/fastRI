# Outside the repository the timing scripts use copies of the old helpers.
if (file.exists("boundary.R")) {
  source("boundary.R")
} else {
  source("../boundary/boundary.R")
}
machines <- c("laptop", "koelsch")

designs <- function() {
  d <- expand.grid(n = c(2304, 3072, 3840), base = c(640, 660, 880, 902))
  d$m <- floor(d$n * d$base / 2048 + 0.5)
  d
}

# Only count rejected proposals inside R. Each attempt at correcting a
# label requires one integer, even if fastRI cannot change that label.
retries <- function(n, m, method) {
  extra <- function(s) { 2^ceiling(log2(s)) / s - 1 }
  if (method == "direct") {
    return(sum(extra(n + 1 - seq_len(min(m, n - m)))))
  }
  cost(n, m, method)$attempts * extra(n)
}

# Require exactly one row per expected combination, independently of order.
complete_rows <- function(x, expected) {
  key <- names(expected)
  stopifnot(all(key %in% names(x)), nrow(x) == nrow(expected),
            !anyDuplicated(x[key]), nrow(merge(x, expected, by = key)) == nrow(expected))
}

fixed_choice <- function(n, m) {
  smaller <- 100 * pmin(m, n - m)
  ifelse(smaller < 32 * n, "direct", ifelse(smaller <= 43 * n, "eighths", "fair"))
}

valid <- function(p) {
  needed <- merge(designs(), expand.grid(machine = machines, task = tasks,
                                         stringsAsFactors = FALSE))
  complete_rows(p, needed)
  stopifnot(all(c(starts, "pick", "previous", "fixed") %in% names(p)),
            all(is.finite(as.matrix(p[starts]))), all(p$previous %in% starts),
            all(p$fixed == fixed_choice(p$n, p$m)),
            all(p$pick == apply(p[starts], 1, function(z) { starts[which.min(z)] })))
  TRUE
}

forecast <- function(anchor, old) {
  groups <- expand.grid(machine = machines, task = tasks, stringsAsFactors = FALSE)
  counts <- unique(designs()$base)
  needed <- rbind(expand.grid(n = 2048, m = c(counts, 820)), data.frame(n = 2049, m = 820))
  complete_rows(anchor, merge(groups, needed))
  complete_rows(old, merge(groups, data.frame(m = counts / 2)))
  ref <- retries(2049, 820, "fair")
  rows <- list()
  for (i in seq_len(nrow(groups))) {
    g <- groups[i, ]
    a <- anchor[anchor$machine == g$machine & anchor$task == g$task, ]
    b <- old[old$machine == g$machine & old$task == g$task, ]
    # Estimate seconds per expected retry for this task on this computer.
    slope <- (a$fair[a$n == 2049] - a$fair[a$n == 2048 & a$m == 820]) / ref
    d <- designs()
    d$machine <- g$machine
    d$task <- g$task
    d$previous <- b$winner[match(d$base / 2, b$m)]
    d$fixed <- fixed_choice(d$n, d$m)
    a <- a[a$n == 2048, ]
    for (method in starts) {
      # Subtract the retries already included in the baseline before scaling.
      d[[method]] <- vapply(seq_len(nrow(d)), function(j) {
        k <- d$base[j]
        baseline <- a[[method]][a$m == k] - slope * retries(2048, k, method)
        baseline * (d$n[j] / 2048) + slope * retries(d$n[j], d$m[j], method)
      }, numeric(1))
    }
    d$pick <- apply(d[starts], 1, function(z) { starts[which.min(z)] })
    rows[[i]] <- d
  }
  p <- do.call(rbind, rows)
  valid(p)
  p
}

check_times <- function(x) {
  needed <- merge(designs()[c("n", "m")],
                  expand.grid(seed = 901:903, task = tasks, method = starts,
                              stringsAsFactors = FALSE))
  complete_rows(x, needed)
  stopifnot(all(c("elapsed", "B") %in% names(x)), all(x$B == 10000),
            all(is.finite(x$elapsed)), all(x$elapsed > 0))
  invisible(TRUE)
}

score <- function(p, x) {
  check_times(x)
  complete_rows(p, merge(designs(), data.frame(task = tasks)))
  med <- aggregate(elapsed ~ n + m + task + method, x, median)
  d <- reshape(med, idvar = c("n", "m", "task"), timevar = "method",
               direction = "wide")
  names(d) <- sub("^elapsed[.]", "", names(d))
  a <- merge(p[setdiff(names(p), starts)], d, by = c("task", "n", "m"))
  best <- pmin(a$direct, a$eighths, a$fair)
  elapsed <- function(method) {
    as.matrix(a[starts])[cbind(seq_len(nrow(a)), match(method, starts))]
  }
  a$winner <- apply(a[starts], 1, function(z) { starts[which.min(z)] })
  a$predicted_ratio <- elapsed(a$pick) / best
  a$previous_ratio <- elapsed(a$previous) / best
  a$fixed_ratio <- elapsed(a$fixed) / best
  a$ms_saved <- 1000 * (elapsed(a$previous) - elapsed(a$pick))
  a
}
