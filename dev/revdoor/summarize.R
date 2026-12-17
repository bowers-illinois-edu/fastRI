# Use the two files produced by run.sh, or the archived results by default.
paths <- commandArgs(trailingOnly = TRUE)
if (!length(paths)) {
  paths <- file.path("dev/revdoor", c("laptop.csv", "koelsch.csv"))
}
runs <- do.call(rbind, lapply(paths, read.csv))
stopifnot(setequal(runs$machine, c("laptop", "koelsch")),
          setequal(runs$package, c("RIQITE", "CMRSS")),
          setequal(runs$engine, c("native", "revdoor")),
          setequal(runs$trial, 1:3),
          setequal(paste(runs$n, runs$m), c("16 8", "20 8", "20 10")),
          all(runs$assignments == choose(runs$n, runs$m)),
          all(runs$peak_mib >= runs$before_mib),
          all(runs$seconds > 0), all(runs$p > 0 & runs$p < 1))
design <- paste(runs$n, runs$m)
stopifnot(all(table(runs$machine, runs$package, design,
                    runs$engine, runs$trial) == 1))

# Do not pool times if the p-value changes across machines, versions or runs.
for (group in split(runs, list(runs$package, design))) {
  if (length(unique(group$p)) != 1L) {
    print(group)
    stop("Different p-values for the same test")
  }
}
medians <- aggregate(cbind(seconds, peak_mib) ~ machine + package + engine +
                       n + m + assignments + p, runs, median)
get_engine <- function(name) {
  subset(medians, engine == name, select = -engine)
}
summary_table <- merge(get_engine("native"), get_engine("revdoor"),
                       by = c("machine", "package", "n", "m", "assignments", "p"),
                       suffixes = c(".native", ".revdoor"))
summary_table$speedup <- summary_table$seconds.native / summary_table$seconds.revdoor
print(summary_table, row.names = FALSE, digits = 6)
