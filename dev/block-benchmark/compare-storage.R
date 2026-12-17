# Run one method at a time in random order within seed. Warm each
# function before timing to separate the loop from first-use compilation.
source("dev/block-benchmark/test-storage.R")
block <- rep(1:200, each = 50)
z <- rep(rep(c(1, 0), each = 25), 200)
measure <- function(method, seed) {
  set.seed(seed)
  elapsed <- system.time({
    draw <- storage_generator(method, block, z, 200, 100)
    first <- draw(100)
    second <- draw(100)
  })[["elapsed"]]
  file <- tempfile()
  saveRDS(list(first, second, .Random.seed), file, compress = FALSE)
  data.frame(method, seed, elapsed, checksum = unname(tools::md5sum(file)))
}
set.seed(902)
jobs <- lapply(901:907, function(seed) {
  data.frame(method = sample(methods_to_time), seed = seed)
})
jobs <- do.call(rbind, jobs)
results <- lapply(seq_len(nrow(jobs)), function(i) {
  measure(jobs$method[i], jobs$seed[i])
})
x <- do.call(rbind, results)
for (group in split(x, x$seed)) {
  stopifnot(length(unique(group$checksum)) == 1)
}
write.csv(x, "storage.csv", row.names = FALSE)
print(aggregate(elapsed ~ method, x, median))
cat("finished\n")
