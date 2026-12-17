source("dev/cmrss-benchmark/analysis.R")
args <- commandArgs(TRUE)
method <- args[1]
size <- as.integer(args[2])
seed <- as.integer(args[3])
n <- 500L
draws <- 20000L
# Load the same namespaces before starting both clocks.
stopifnot(requireNamespace("CMRSS"), requireNamespace("RIQITE"))
set.seed(seed)
elapsed <- system.time(fit <- analyze(n, draws, method, size))[["elapsed"]]
state <- .Random.seed
line <- grep("^VmHWM:", readLines("/proc/self/status"), value = TRUE)
peak <- as.numeric(strsplit(line, "[[:space:]]+")[[1]][2]) / 1024
stopifnot(nrow(fit$bounds) == n, any(is.finite(fit$bounds$lower)),
          is.finite(fit$test$p.value))
file <- tempfile()
saveRDS(list(fit$test, fit$bounds, state), file, version = 2, compress = FALSE)
row <- data.frame(n, draws, method, size, seed, elapsed, peak,
                  p = fit$test$p.value, finite = sum(is.finite(fit$bounds$lower)),
                  checksum = unname(tools::md5sum(file)))
write.csv(row, paste0("runs/", paste(args, collapse = "-"), ".csv"), row.names = FALSE)
