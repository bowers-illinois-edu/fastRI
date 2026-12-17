# Run from the package root. The worker compares the serialized data
# directly. The stored hashes also let us check across machines.
read_runs <- function(machine) {
  path <- paste0("dev/batch-benchmark/combined-", machine, ".csv")
  x <- read.csv(path)
  stopifnot(nrow(x) == 72L, all(x$total >= x$scoring), all(x$peak_mib > 0),
            all(x$p >= 0 & x$p <= 1), all(nchar(x$sha256) == 64L),
            setequal(x$seed, 901:903), setequal(x$B, c(1000, 10000)),
            setequal(x$engine, c("matrix", "direct")),
            all(with(x, table(seed, method, B, engine)) == 1))
  x$machine <- machine
  x
}

runs <- rbind(read_runs("laptop"), read_runs("koelsch"))
by_design <- split(runs$sha256, with(runs, interaction(package, B, seed)))
stopifnot(length(by_design) == 12L,
          all(vapply(by_design, function(x) { length(unique(x)) == 1L }, logical(1))))
times <- aggregate(cbind(scoring, combining, total, peak_mib) ~
                   machine + package + B + method + engine, runs, median)
both <- merge(subset(times, engine == "matrix"), subset(times, engine == "direct"),
              by = c("machine", "package", "B", "method"), suffixes = c(".matrix", ".direct"))
both$speedup <- both$total.matrix / both$total.direct
print(both[, c("machine", "package", "B", "method", "total.matrix", "total.direct",
               "speedup", "peak_mib.matrix", "peak_mib.direct")], digits = 5, row.names = FALSE)
