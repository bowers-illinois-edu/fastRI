# Reuse the earlier whole-test timer and p-value checks. Run each build
# in a separate process so fastRI's registered symbols cannot be mixed.
args <- commandArgs(TRUE)
build <- args[1]
seed <- as.integer(args[2])
stopifnot(build %in% c("candidate", "baseline", "switch"), seed %in% 901:903)
.libPaths(c(build, .libPaths()))
library(fastRI)
stopifnot(normalizePath(find.package("fastRI")) ==
            normalizePath(file.path(build, "fastRI")))
source("../study.R")
source("measure.R")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
cases <- list()
for (n in c(2047, 2048, 2049, 2304, 3072, 3640, 3641, 3840, 10922, 10923)) {
  for (pct in c(40, 45)) {
    cases[[paste(n, pct, sep = "-")]] <- design(n, round(n * pct / 100))
  }
}
cases[["2049-25"]] <- design(2049, 512)
cases$mixed <- designs()$interior
set.seed(seed)
order <- sample(names(cases))
invisible(measure("mixed", 1000, 777, "rule", 0))
for (i in seq_along(order)) {
  invisible(gc())
  row <- measure(order[i], 10000, seed, "rule", i)
  write.table(data.frame(build, row), "times.csv", append = file.exists("times.csv"),
              col.names = !file.exists("times.csv"), row.names = FALSE, sep = ",")
}
cat(build, seed, "verified\n")
