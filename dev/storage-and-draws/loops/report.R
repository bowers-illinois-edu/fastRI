# R may write the last decimal of p differently on the two machines.
# Match the exact counts and ordered results as in the previous study.
read_runs <- function(name) {
  x <- read.csv(paste0(name, ".csv"))
  stopifnot(nrow(x) == 198, !anyDuplicated(x[c("build", "id", "seed")]),
            all(abs(x$p - (1 + x$hits) / (1 + x$B)) <= 1e-15))
  x[order(x$id, x$build, x$seed), ]
}
a <- read_runs("laptop")
b <- read_runs("koelsch")
for (key in setdiff(names(a), c("elapsed", "cpu", "p"))) {
  stopifnot(identical(a[[key]], b[[key]]))
}

compare <- function(x, machine, clock) {
  # Compare integer milliseconds so that a tie cannot be counted as a win.
  z <- split(x, x$id)
  results <- lapply(z, function(g) {
    get_ms <- function(build) {
      rows <- g[g$build == build, ]
      stopifnot(identical(rows$seed, 901:903))
      round(rows[[clock]] * 1000)
    }
    old <- get_ms("switch")
    new <- get_ms("loops")
    base <- get_ms("baseline")
    n <- g$units[1]
    choice <- if (g$id[1] == "mixed") {
      "mixed"
    } else if (g$id[1] == "2049-25") {
      "direct"
    } else if (n %in% c(2049, 2304, 3072, 3640, 10922)) {
      "15-bit"
    } else {
      "R"
    }
    data.frame(machine, clock, id = g$id[1], n, treated = g$treated[1], choice,
               current = median(base), single = median(old), separate = median(new),
               saved = median(old) - median(new), wins = sum(new < old),
               ties = sum(new == old), vs_current = median(base) - median(new))
  })
  d <- do.call(rbind, results)
  d[order(d$n, d$treated), ]
}

out <- rbind(compare(a, "laptop", "elapsed"), compare(b, "koelsch", "elapsed"),
             compare(a, "laptop", "cpu"), compare(b, "koelsch", "cpu"))
write.csv(out, "summary.csv", row.names = FALSE)
for (g in split(out, list(out$machine, out$clock, out$choice))) {
  print(data.frame(g[1, c("machine", "clock", "choice")], faster = sum(g$saved > 0),
                   tied = sum(g$saved == 0), slower = sum(g$saved < 0),
                   median_saved_ms = median(g$saved),
                   faster_than_current = sum(g$vs_current > 0)), row.names = FALSE)
}
