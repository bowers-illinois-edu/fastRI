# Check the saved analyses and replay the same draws outside the timings.
# Holding both sets of sums here leaves each worker's memory peak intact.
source("dev/cmrss-benchmark/public.R")
folder <- commandArgs(TRUE)[1]
methods_used <- lapply(c(2, 6, 10, 30), function(s) {
  list(name = "Stephenson", s = s, scale = FALSE)
})
replay <- function(seed, engine) {
  set.seed(seed)
  nulls <- lapply(1:4, function(i) {
    public_null(500L, 250L, methods_used, 10000L, engine = engine)
  })
  list(nulls = nulls, state = .Random.seed)
}
for (seed in 601:603) {
  saved <- function(engine) {
    readRDS(file.path(folder, paste0(seed, "-", engine, ".rds")))
  }
  mat <- saved("matrix")
  direct <- saved("direct")
  stopifnot(identical(mat, direct))
  ref <- replay(seed, "matrix")
  stopifnot(identical(ref$state, mat$state),
            identical(ref, replay(seed, "direct")))
  cat("Matched four null distributions, both sides, test, bounds and RNG for",
      seed, "\n")
}
files <- list.files(folder, pattern = "^[0-9]+-.*[.]csv$", full.names = TRUE)
rows <- do.call(rbind, lapply(files, read.csv))
stopifnot(nrow(rows) == 9, all(table(rows$seed, rows$engine) == 1))
write.csv(rows, file.path(folder, "public-koelsch.csv"), row.names = FALSE)
print(aggregate(cbind(elapsed, peak_mib) ~ engine, rows, median))
print(aggregate(null_seconds ~ engine, rows, median))
