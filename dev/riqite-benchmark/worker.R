source("dev/riqite-benchmark/analysis.R")
args <- commandArgs(TRUE)
method <- args[1]
draws <- as.integer(args[2])
seed <- as.integer(args[3])
stopifnot(requireNamespace("RIQITE", quietly = TRUE),
          packageVersion("RIQITE") == "1.0.2")
n <- 1000L
set.seed(seed)
elapsed <- system.time(result <- analyze(n, draws, method))[["elapsed"]]
state <- .Random.seed
if (Sys.info()[["sysname"]] == "Darwin") {
  # laptop.py reads peak resident memory when the R process exits.
  peak <- NA_real_
} else {
  line <- grep("^VmHWM:", readLines("/proc/self/status"), value = TRUE)
  peak <- as.numeric(strsplit(line, "[[:space:]]+")[[1]][2]) / 1024
}
stopifnot(nrow(result$sums) == draws, length(result$lower) == n,
          any(is.finite(result$lower)), result$p > 0, result$p < 1)
# Compare the ordered sums and every lower limit outside the timed code.
checksum <- function(x) {
  file <- tempfile()
  saveRDS(x, file, version = 2, compress = FALSE)
  unname(tools::md5sum(file))
}
row <- data.frame(n, draws, seed, method, elapsed, peak, p = result$p,
                  finite = sum(is.finite(result$lower)),
                  sums = checksum(result$sums), limits = checksum(result$lower),
                  rng = checksum(state))
folder <- Sys.getenv("RIQITE_RUN_DIR", "runs")
write.csv(row, file.path(folder, paste0(paste(args, collapse = "-"), ".csv")),
          row.names = FALSE)
