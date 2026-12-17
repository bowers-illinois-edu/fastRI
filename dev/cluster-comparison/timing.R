library(fastRI)
library(randomizr)
source("methods.R")
out <- commandArgs(trailingOnly = TRUE)
stopifnot(length(out) == 1L, !file.exists(out))
methods <- c("randomizr", "collapsed", "fastRI")
for (blocked in c(FALSE, TRUE)) {
  d <- schools(blocked)
  first <- !duplicated(d$id)
  block <- if (blocked) { d$strata[first] } else { rep(1L, sum(first)) }
  for (method in methods) { invisible(assignments(d, method, 20L)) }
  for (B in c(1000L, 10000L)) {
    for (trial in 1:3) {
      # Put each method first once for each design and draw count.
      for (method in methods[(0:2 + trial - 1L) %% 3L + 1L]) {
        set.seed(6900L + trial)
        gc()
        start <- proc.time()[["elapsed"]]
        G <- assignments(d, method, B)
        seconds <- proc.time()[["elapsed"]] - start
        Z <- G[first, , drop = FALSE]
        stopifnot(is.integer(G), identical(dim(G), c(1000L, B)),
                  all(Z %in% 0:1), all(rowsum(Z, block) == d$target),
                  identical(unname(G), unname(Z[d$id, , drop = FALSE])))
        rm(G, Z)
        row <- data.frame(R = as.character(getRversion()),
                          fastRI = as.character(packageVersion("fastRI")),
                          randomizr = as.character(packageVersion("randomizr")),
                          blocked, B, trial, method, seconds)
        write.table(row, out, append = file.exists(out), row.names = FALSE,
                    col.names = !file.exists(out), sep = ",")
      }
    }
  }
}
print(aggregate(seconds ~ blocked + B + method, read.csv(out), median))
