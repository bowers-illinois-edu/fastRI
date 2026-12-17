source("R/assignment-batches.R")
source("R/complete-randomization.R")
source(file.path(Sys.getenv("RIQITE_R", "../RIQITE/R"), "whole_numbers.R"))
source("dev/batch-benchmark/workload.R")
args <- commandArgs(TRUE)
n <- as.numeric(args[1])
size <- as.numeric(args[2])
method <- args[3]
trial <- as.integer(args[4])
draws <- 2e7 / n
seed <- 1700 + trial
# Compile on a small case before timing. Linux reports peak resident
# memory for the whole R process, including startup and the warmup.
invisible(run_draws(100, 10, 4, method))
set.seed(seed)
elapsed <- system.time(result <- run_draws(n, draws, size, method))[["elapsed"]]
state <- .Random.seed
line <- grep("^VmHWM:", readLines("/proc/self/status"), value = TRUE)
peak <- as.numeric(strsplit(line, "[[:space:]]+")[[1]][2]) / 1024
# Check every rank sum, not just the rounded p-value, outside timed code.
digest <- function(object) {
  path <- tempfile()
  saveRDS(object, path, compress = FALSE, version = 2)
  unname(tools::md5sum(path))
}
row <- data.frame(n, draws, size, method, trial, seed, elapsed, peak,
                  rng = digest(state), scores = digest(result))
write.csv(row, paste0("runs/", paste(args, collapse = "-"), ".csv"), row.names = FALSE)
