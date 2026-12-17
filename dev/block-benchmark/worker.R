source("dev/block-benchmark/generators.R")
args <- commandArgs(TRUE)
method <- args[1]
width <- as.integer(args[2])
seed <- as.integer(args[3])
n <- 10000L
block <- rep(seq_len(n / width), each = width)
z <- rep(rep(c(1, 0), each = width / 2), n / width)
set.seed(seed)
elapsed <- system.time({
  draw <- existing_generator(method, block, z, 200, 100)
  first <- draw(100)
  second <- draw(100)
})[["elapsed"]]
line <- grep("^VmHWM:", readLines("/proc/self/status"), value = TRUE)
peak <- as.numeric(strsplit(line, "[[:space:]]+")[[1]][2]) / 1024
# Check all block totals outside the timing and memory measurements.
for (a in list(first, second)) {
  stopifnot(all(dim(a) == c(n, 100)), all(a %in% 0:1),
            all(rowsum(a, block) == width / 2))
}
# Compare the same draws in one batch without including this extra
# computation in the time or peak resident memory measurement.
if (method == "fastperm") {
  state <- .Random.seed
  set.seed(seed)
  all_draws <- blocked_randomization_batches(z, block, 200, 200)
  stopifnot(identical(cbind(first, second), all_draws()),
            identical(state, .Random.seed))
}
row <- data.frame(method, width, seed, elapsed, peak)
write.csv(row, paste0("blocks/", paste(args, collapse = "-"), ".csv"), row.names = FALSE)
