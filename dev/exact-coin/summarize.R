# Run from dev/exact-coin with one or more directories created by run.py.
# Check that every measurement belongs to a method we verified on that case.
summarize_run <- function(directory) {
  log <- readLines(file.path(directory, "agreement.log"))
  stopifnot(tail(log, 1) == "finished")
  a <- read.table(text = grep(" (greater|less) ", log, value = TRUE),
                  col.names = c("design", "side", "observed", "ref", "fast", "coin"))
  stopifnot(nrow(a) == 54, all(table(a$design, a$side) == 1),
            all(abs(a$fast/a$ref - 1) <= 1e-10), all(abs(a$coin/a$ref - 1) <= 1e-10),
            all((a$fast <= .05) == (a$ref <= .05)),
            all((a$coin <= .05) == (a$ref <= .05)))
  message(directory, " verified ", nrow(a), " comparisons")
  upper <- subset(a, side == "greater")
  t <- read.csv(file.path(directory, "times.csv"))
  m <- read.csv(file.path(directory, "peak.csv"))
  stopifnot(nrow(t) == 96, nrow(m) == 46, all(t$calls > 0),
            all(t$seconds > 0), all(t$cpu > 0), all(m$peak_mib > 0))

  result <- list()
  for (d in names(cases)) {
    methods <- c("baseline", "fastRI", "coin")
    if (d %in% c("pairs", "varying_pairs")) {
      methods <- c(methods, "paired")
    }
    for (method in methods) {
      times <- t[t$design == d & t$method == method, ]
      peaks <- m[m$design == d & m$method == method, ]
      stopifnot(identical(sort(peaks$trial), 1:2))
      if (method == "baseline") {
        stopifnot(all(is.na(peaks$p)), !nrow(times))
        p <- elapsed <- cpu <- NA_real_
      } else {
        p <- upper$ref[upper$design == d]
        stopifnot(length(p) == 1, identical(sort(times$trial), 1:6),
                  all(abs(c(peaks$p, times$p)/p - 1) < 1e-10))
        # Each timed batch can contain a different number of calls.
        elapsed <- 1000 * times$seconds / times$calls
        cpu <- 1000 * times$cpu / times$calls
      }
      result[[length(result) + 1]] <- data.frame(
        machine = basename(directory), design = d, method, reference_p = p,
        elapsed_ms = median(elapsed), min_ms = min(elapsed), max_ms = max(elapsed),
        cpu_ms = median(cpu), peak_mib = median(peaks$peak_mib),
        max_mib = max(peaks$peak_mib))
    }
  }
  do.call(rbind, result)
}

source("cases.R")
directories <- commandArgs(TRUE)
stopifnot(length(directories) > 0)
write.csv(do.call(rbind, lapply(directories, summarize_run)), row.names = FALSE)
