# Read the same raw inputs on both hosts. In the earlier study, generating
# normal outcomes independently changed some of the last recorded digits.
library(fastRI)
source("dev/riposte-sums/joint.R")
RNGkind("Mersenne-Twister", sample.kind = "Rejection")
args <- commandArgs(trailingOnly = TRUE)
file <- file.path(Sys.getenv("HUBER_WORK"), "outcomes.rds")
if (args[1] == "inputs") {
  set.seed(63)
  saveRDS(rnorm(5000), file, compress = FALSE)
  quit("no")
}
engine <- args[1]
n <- as.integer(args[2])
kind <- args[3]
B <- as.integer(args[4])
seed <- as.integer(args[5])
directory <- args[6]
eval_batch <- NULL
if (length(args) == 7L && args[7] != "all") {
  eval_batch <- as.integer(args[7])
  stopifnot(engine == "both", eval_batch %in% c(128L, 512L, 2048L), eval_batch <= B)
}
stopifnot(engine %in% c("joint", "replay", "cov", "eval", "both"), n %in% c(500L, 5000L),
          kind %in% c("places2", "digits15"))
block <- factor(rep(seq_len(n / 50L), each = 50L))
z <- rep(rep(1:0, each = 25L), n / 50L)
y <- readRDS(file)[seq_len(n)]
decimals <- NULL
if (kind == "places2") {
  y <- round(y, 2)
  decimals <- 2L
}

# Warm up the same code on the first two blocks, outside the timer.
trial <- function(i, draws) {
  set.seed(seed)
  joint_minp(y[i], z[i], droplevels(block[i]), draws, batch_size = 128L,
             decimals = decimals, replay = engine == "replay",
             cpp_cov = engine %in% c("cov", "both"), cpp_eval = engine %in% c("eval", "both"),
             eval_batch = eval_batch)
}
invisible(trial(1:100, 8L))
invisible(gc())
result <- trial(seq_len(n), B)
after <- .Random.seed
if (engine != "replay") {
  stopifnot(identical(result$draws_per_call, pmin(128L, B - seq.int(0L, B - 1L, by = 128L))))
}
stopifnot(ncol(result$components) == 7L, nrow(result$components) == B + 1L)
summary <- data.frame(n, kind, B, seed, engine, p = result$p.value, result$times)
if (length(args) == 7L) {
  stopifnot(engine == "both", length(result$quadratic$num) == B + 1L)
  summary$eval_batch <- args[7]
}
write.csv(summary, file.path(directory, "times.csv"), row.names = FALSE)
# Check the exact values and all seven p-values on every row. Include
# the RNG state, but exclude timings and implementation-specific counters.
check <- list(result$sums, result$kept, result$quadratic, result$components,
              result$combined, result$p.value, after)
saveRDS(check, file.path(directory, "check.rds"), compress = FALSE)
