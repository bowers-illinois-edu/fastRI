# Run after run.py from dev/exact-coin. Compare the two storage methods
# in the same build with the same input checks and timing rules.
args <- commandArgs(TRUE)
directory <- args[1]
log <- readLines(file.path(directory, "agreement.log"))
stopifnot(tail(log, 1) == "finished")
targets <- read.table(text = grep(" greater ", log, value = TRUE))
source("cases.R")
library(fastRI)
exact_tail <- getFromNamespace(".exact_linear_tail", "fastRI")
batch <- tempfile()
results <- list()
for (design in names(cases)) {
  x <- cases[[design]]
  target <- targets$V4[targets$V1 == design]
  stopifnot(length(target) == 1)
  # Check actual allocation outside the timed calls.
  array <- exact_tail(x$score, x$z, x$block, diagnostics = TRUE)
  map <- exact_tail(x$score, x$z, x$block, max_array_bytes = 0, diagnostics = TRUE)
  stopifnot(array$storage == "array", map$storage == "map",
            array$array_bytes > 0, array$array_bytes <= 2^21, map$array_bytes == 0,
            abs(array$p.value / target - 1) < 1e-10,
            abs(map$p.value / target - 1) < 1e-10)
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    c("--vanilla", "worker.R", design, "storage",
                      shQuote(batch), sprintf("%.17g", target)),
                    env = c("OPENBLAS_NUM_THREADS=1", "OMP_NUM_THREADS=1",
                            "MKL_NUM_THREADS=1", "VECLIB_MAXIMUM_THREADS=1"))
  stopifnot(status == 0L)
  d <- read.csv(batch)
  stopifnot(all(d$design == design), all(table(d$trial, d$method) == 1),
            nrow(d) == 12L, setequal(d$method, c("map", "array")),
            all(abs(d$p / target - 1) < 1e-10))
  d$array_bytes <- ifelse(d$method == "array", array$array_bytes, 0)
  results[[design]] <- d
}
measurements <- do.call(rbind, results)
write.csv(measurements, file.path(directory, "storage.csv"), row.names = FALSE)
print(aggregate(cbind(elapsed_ms = 1000 * seconds / calls,
                      cpu_ms = 1000 * cpu / calls) ~ design + method + array_bytes,
                measurements, median), digits = 5)
