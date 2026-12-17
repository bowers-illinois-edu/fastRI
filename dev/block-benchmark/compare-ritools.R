# Use the same adapters and check against RItools before collecting timings.
source("dev/block-benchmark/test-storage.R")

# Cap each batch at one million entries for both generators.
measure_pair <- function(n, seed, first_method, draws) {
  block <- rep(seq_len(n / 50), each = 50)
  z <- rep(rep(c(1, 0), each = 25), n / 50)
  size <- 1e6 / n
  methods <- c("fastperm", "RItools")
  batches <- draws / size
  results <- list()
  elapsed <- numeric()
  for (method in c(first_method, setdiff(methods, first_method))) {
    set.seed(seed)
    elapsed[method] <- system.time({
      draw <- existing_generator(method, block, z, draws, size)
      assignments <- lapply(seq_len(batches), function(i) { draw(size) })
    })[["elapsed"]]
    results[[method]] <- list(assignments, .Random.seed)
  }
  stopifnot(identical(results$fastperm, results$RItools))
  data.frame(n, draws, seed, first_method,
             fastperm = elapsed[["fastperm"]], RItools = elapsed[["RItools"]])
}

# Each method runs first once per seed and study size.
set.seed(902)
jobs <- expand.grid(n = c(10000, 100000), seed = 901:907,
                    first_method = c("fastperm", "RItools"), stringsAsFactors = FALSE)
jobs <- jobs[sample(nrow(jobs)), ]
# The second run holds the number of draws fixed at the larger study size.
fixed <- "--fixed" %in% commandArgs(trailingOnly = TRUE)
if (fixed) {
  jobs <- subset(jobs, n == 100000)
  jobs$draws <- 200
} else {
  jobs$draws <- 2e6 / jobs$n
}
x <- do.call(rbind, Map(measure_pair, jobs$n, jobs$seed, jobs$first_method, jobs$draws))
write.csv(x, if (fixed) { "fixed.csv" } else { "ritools.csv" }, row.names = FALSE)
print(aggregate(cbind(fastperm, RItools) ~ n + first_method, x, median))
cat("finished\n")
